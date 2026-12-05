import sys, csv, json, time, statistics, math, concurrent.futures
from pathlib import Path
ROOT=Path(__file__).resolve().parent
import run_study as study
DEST=ROOT/'rerun_daily_results'
ENDPOINT_DATA=ROOT/'per_run_results.csv'

def snapshot(s,is_robot):
    inf=s.robot_inf if is_robot else s.ctrl_inf
    cad=s.cad_robot if is_robot else s.cad_ctrl
    return (sum(v>0 for v in inf.values()),sum(inf.values()),sum(cad.values())/(s.rows*s.cols))

def run_chunk(task):
    arrival,start=task
    runner,sim=study.get_modules('corrected')
    original_daily=sim.FieldSimulation._apply_daily_processes
    original_place=sim.FieldSimulation._place_shared_infestations
    holder={}
    def place(s):
        result=original_place(s)
        s.trace={False:[snapshot(s,False)],True:[snapshot(s,True)]}
        holder['s']=s
        return result
    def daily(s,inf,days,is_robot=False):
        for _ in range(days):
            original_daily(s,inf,1,is_robot=is_robot)
            s.trace[is_robot].append(snapshot(s,is_robot))
    sim.FieldSimulation._place_shared_infestations=place
    sim.FieldSimulation._apply_daily_processes=daily
    rows=[]
    finals=[]
    for seed in range(start,start+20):
        out=runner.run_once(sim,study.params(arrival,7),seed)
        s=holder['s']
        assert len(s.trace[False])==105-arrival
        assert len(s.trace[True])==105-arrival
        for t,(ctrl,robot) in enumerate(zip(s.trace[False],s.trace[True])):
            row=dict(arrival_dap=arrival,interval_days=7,seed=seed,dap=arrival+t)
            for field,values in [('ctrl',ctrl),('robot',robot)]:
                for metric,value in zip(('plants','insects','cad_mean'),values):
                    row[field+'_'+metric]=value
            rows.append(row)
        final=dict(arrival_dap=arrival,seed=seed)
        for field in ('ctrl','robot'):
            for metric in study.METRICS:
                final[field+'_'+metric]=out[field+'_'+metric][-1]
        finals.append(final)
    return rows,finals

def main():
    DEST.mkdir(exist_ok=True)
    start=time.time()
    archived={}
    with ENDPOINT_DATA.open() as f:
        for row in csv.DictReader(f):
            if row['version']=='corrected' and row['interval_days']=='7':
                archived[(int(row['arrival_dap']),int(row['seed']))]=row
    rows=[]
    checked=0
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        futures=[pool.submit(run_chunk,(a,s)) for a in (30,45,60) for s in range(1,201,20)]
        for future in concurrent.futures.as_completed(futures):
            batch,finals=future.result()
            rows.extend(batch)
            for final in finals:
                old=archived[(final['arrival_dap'],final['seed'])]
                for field in ('ctrl','robot'):
                    for metric in study.METRICS:
                        key=field+'_'+metric
                        assert final[key]==float(old[key]),(final['arrival_dap'],final['seed'],key)
                checked+=1
            print(f'{checked}/600 replicates retained and endpoint-matched, {time.time()-start:.1f}s',flush=True)
    rows.sort(key=lambda r:(r['arrival_dap'],r['seed'],r['dap']))
    study.write_csv(DEST/'daily_per_replicate.csv',rows)
    groups={}
    for row in rows:
        groups.setdefault((row['arrival_dap'],row['dap']),[]).append(row)
    summary=[]
    for (arrival,dap),group in sorted(groups.items()):
        result=dict(arrival_dap=arrival,interval_days=7,dap=dap,runs=len(group))
        assert len(group)==200
        for metric in ('plants','insects','cad_mean'):
            for field in ('ctrl','robot'):
                values=[r[field+'_'+metric] for r in group]
                mean,lo,hi=study.mean_ci(values)
                result.update({field+'_'+metric+'_mean':mean,field+'_'+metric+'_ci_low':lo,field+'_'+metric+'_ci_high':hi})
            values=[r['robot_'+metric]-r['ctrl_'+metric] for r in group]
            mean,lo,hi=study.mean_ci(values)
            result.update({'diff_'+metric+'_mean':mean,'diff_'+metric+'_ci_low':lo,'diff_'+metric+'_ci_high':hi})
        summary.append(result)
    study.write_csv(DEST/'daily_summary.csv',summary)
    (DEST/'verification.json').write_text(json.dumps(dict(replicates=checked,endpoint_matches='All 5 outcomes in both fields match archived corrected results exactly for all 600 replicates.',sampling='Initial state at arrival, followed by end-of-biological-day values. Each field retains the original sequence of random draws.',interval_days=7,arrival_days=[30,45,60],seed_range=[1,200],runtime_seconds=time.time()-start),indent=2)+'\n')
    print('DONE',flush=True)

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description='Reproduce the daily trajectories for Figure 4.')
    parser.add_argument('--endpoint-data',type=Path,default=ENDPOINT_DATA)
    parser.add_argument('--out-dir',type=Path,default=DEST)
    args=parser.parse_args()
    ENDPOINT_DATA=args.endpoint_data.resolve()
    DEST=args.out_dir.resolve()
    main()
