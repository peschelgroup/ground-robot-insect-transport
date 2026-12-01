import concurrent.futures
import csv
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import shutil
import statistics
import time

ROOT = Path(__file__).resolve().parent
DEST = ROOT / 'rerun_results'
SOURCE = ROOT / 'FieldSimulation_v5_6_original.py'
RUNNER = ROOT / 'batch_runner.py'
METRICS = ('plants', 'insects', 'di', 'cad_mean', 'cad_eil')

def get_modules(version):
    spec = importlib.util.spec_from_file_location('batch_runner_local', ROOT / 'batch_runner.py')
    runner = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(runner)
    sim = runner.load_simulation(ROOT / ('FieldSimulation_v5_6_' + version + '.py'))
    return runner, sim

def params(arrival, interval):
    season = 104 - arrival
    rounds = season // interval
    return dict(width=50, length=50, row_spacing=2.5, plant_spacing=.17,
                init=30, insect_min=100, insect_max=1000, h_plant=None, h_ft=.36,
                kvar=20, rounds=rounds, days=interval, arrival_dap=arrival,
                contact_start_dap=49, contact_full_dap=72,
                tail_days=season-rounds*interval, walk_base=.01, walk_crowd=.02,
                within_row=2/3, cross_survival=1)

def run_chunk(task):
    version, arrival, interval, seed_start, count = task
    runner, sim = get_modules(version)
    p = params(arrival, interval)
    results = []
    for seed in range(seed_start, seed_start + count):
        out = runner.run_once(sim, p, seed)
        row = dict(version=version, arrival_dap=arrival, interval_days=interval, seed=seed)
        for field in ('ctrl', 'robot'):
            for metric in METRICS:
                row[field + '_' + metric] = out[field + '_' + metric][-1]
        row['passes'] = p['rounds']
        row['contact_passes'] = out['contact_passes']
        row['full_contact_passes'] = out['full_contact_passes']
        results.append(row)
    return results

def prepare():
    DEST.mkdir(parents=True, exist_ok=True)
    for name in ('FieldSimulation_v5_6_original.py', 'FieldSimulation_v5_6_corrected.py', 'batch_runner.py'):
        if not (ROOT / name).is_file():
            raise FileNotFoundError(name)

def verify():
    import copy
    import random
    runner, sim = get_modules('corrected')
    for population in (0.0, .5, .8, 1., 1.5, 2., 100., 1000.):
        s = object.__new__(sim.FieldSimulation)
        s.root = s.robot_fc = runner._NullGUI()
        s.running = True
        s.col = s.row = 0
        s.cols = 2
        s.rows = s.direction = s.speed = 1
        s.contact_prob = 1.
        s.robot_inf = {(0, 0): population}
        s.robot_insects = 0.
        s.steps_since_infest = 0
        s.move()
        assert math.isclose(s.robot_inf[(0, 0)] + s.robot_insects, population)
        assert s.robot_inf[(0, 0)] >= min(population, 1.)
    s = object.__new__(sim.FieldSimulation)
    s.rows = s.cols = 3
    s.K_map = {(c, r): 1000. for c in range(3) for r in range(3)}
    s.cad_ctrl = {}
    inf = {(0, 0): .3, (1, 1): 500.}
    state = random.getstate()
    a = copy.deepcopy(s)
    ia = dict(inf)
    a._apply_daily_processes(ia, 14)
    random.setstate(state)
    b = copy.deepcopy(s)
    ib = dict(inf)
    b._apply_daily_processes(ib, 7)
    b._apply_daily_processes(ib, 7)
    assert ia == ib and a.cad_ctrl == b.cad_ctrl
    low = {(0, 0): .3}
    s._apply_daily_processes(low, 7)
    assert not low
    return dict(collection_conservation='passed', daily_partition_invariance='passed',
                daily_extinction='passed')

def mean_ci(xs):
    mean = statistics.mean(xs)
    half = 1.96 * statistics.stdev(xs) / math.sqrt(len(xs))
    return mean, mean-half, mean+half

def summarize(rows):
    summaries = []
    for arrival in (30,45,60):
        for interval in (3,7,14,28):
            grouped = {version: sorted([r for r in rows if r['version']==version and
                       r['arrival_dap']==arrival and r['interval_days']==interval],
                       key=lambda r:r['seed']) for version in ('original','corrected')}
            for metric in METRICS:
                item = dict(arrival_dap=arrival, interval_days=interval, outcome=metric,
                            runs=200, passes=grouped['original'][0]['passes'])
                effects = {}
                for version, group in grouped.items():
                    assert len(group) == 200
                    ctrl = [r['ctrl_'+metric] for r in group]
                    robot = [r['robot_'+metric] for r in group]
                    effect = [b-a for a,b in zip(ctrl,robot)]
                    effects[version] = effect
                    item[version+'_control'] = statistics.mean(ctrl)
                    item[version+'_robot'] = statistics.mean(robot)
                    m,lo,hi = mean_ci(effect)
                    item[version+'_effect'] = m
                    item[version+'_effect_ci_low'] = lo
                    item[version+'_effect_ci_high'] = hi
                    item[version+'_robot_control_ratio'] = statistics.mean(robot)/statistics.mean(ctrl)
                delta = [b-a for a,b in zip(effects['original'],effects['corrected'])]
                m,lo,hi = mean_ci(delta)
                item.update(effect_change=m, effect_change_ci_low=lo, effect_change_ci_high=hi,
                            effect_change_percent=100*m/item['original_effect'])
                for field in ('control','robot'):
                    item[field+'_change_percent'] = 100*(item['corrected_'+field]/item['original_'+field]-1)
                summaries.append(item)
    return summaries

def write_csv(path, rows):
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

def main():
    started = time.time()
    prepare()
    checks = verify()
    print('Verification passed. Beginning 4,800 seasons.', flush=True)
    tasks = [(v,a,d,seed,25) for a in (30,45,60) for d in (3,7,14,28)
             for v in ('original','corrected') for seed in range(1,201,25)]
    all_rows = []
    checkpoint = DEST / 'rerun-checkpoint.jsonl'
    with checkpoint.open('w') as log, concurrent.futures.ProcessPoolExecutor(max_workers=min(4,os.cpu_count() or 1)) as pool:
        futures = [pool.submit(run_chunk, task) for task in tasks]
        for future in concurrent.futures.as_completed(futures):
            result = future.result()
            all_rows.extend(result)
            for row in result:
                log.write(json.dumps(row)+'\n')
            log.flush()
            print(f'{len(all_rows)}/4800 seasons complete, {time.time()-started:.1f} s', flush=True)
    all_rows.sort(key=lambda r:(r['arrival_dap'],r['interval_days'],r['version'],r['seed']))
    write_csv(DEST/'per_run_results.csv', all_rows)
    summary = summarize(all_rows)
    write_csv(DEST/'scenario_comparison.csv', summary)
    metadata = dict(runs_per_scenario_per_version=200, seed_range=[1,200],
                    source_sha256=hashlib.sha256(SOURCE.read_bytes()).hexdigest(),
                    runner_sha256=hashlib.sha256(RUNNER.read_bytes()).hexdigest(),
                    verification=checks, runtime_seconds=time.time()-started,
                    parameters=[params(a,d) for a in (30,45,60) for d in (3,7,14,28)],
                    changes=['Conserve collection while retaining up to one aphid on donor plant.',
                             'Apply extinction threshold after CAD accumulation each day, rather than after each pass interval.'],
                    unchanged='Release rule, biological coefficients, schedules, starting fields, and all other simulation rules.',
                    comparison='Both versions rerun locally, not a comparison with rounded manuscript tables.')
    (DEST/'run_details.json').write_text(json.dumps(metadata,indent=2)+'\n')
    print('DONE '+str(DEST), flush=True)

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='Reproduce the main study and original-code comparison.')
    parser.add_argument('--check-only', action='store_true', help='Run model verification without the Monte Carlo study.')
    args = parser.parse_args()
    if args.check_only:
        print(json.dumps(verify(), indent=2))
    else:
        main()
