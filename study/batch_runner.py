"""
batch_runner.py – headless Monte Carlo runner for FieldSimulation (v5.6)
=======================================================================

Runs the Control-vs-Robot simulation many times WITHOUT the GUI, using the
exact same biology and robot code as the GUI file (it imports it), and
writes the results to CSV. Useful for Monte Carlo statistics and
sensitivity analyses.

Each Monte Carlo run:
  1. draws a new per-plant K map (if K variation > 0),
  2. places the same initial infestations in both fields,
  3. repeats for N rounds:  robot pass (robot field only)  ->  `days` days
     of reproduction + natural dispersal (both fields),
     (season counted in days after planting: from aphid arrival to season end;
      the robot touches a growing share of plants between V8 and canopy closure)
  4. records infested plants, total insects, the Mensah et al. (2005) damage
     index (DI) and cumulative aphid-days (CAD) in both fields after each round.

Unlike the GUI, the field is NOT re-seeded between cycles: one MC run is one
continuous season, from aphid arrival (--arrival-dap) to season end
(--season-end-dap), unless --season-days is given.

Examples
--------
  python batch_runner.py                                   # defaults, 200 runs
  python batch_runner.py --runs 500 --rounds 15            # 45-day season
  python batch_runner.py --sweep h_ft=0.1,0.2,0.36,0.6     # sensitivity to detachment per foot
  python batch_runner.py --sweep plant_spacing=0.17,0.5    # stand density
  python batch_runner.py --sweep kvar=0,10,20,30 --out kvar_sweep.csv
  python batch_runner.py --sweep r=0.08,0.12,0.16 --per-run-csv runs.csv
  python batch_runner.py --sweep days=3,7,14,28                    # pass-frequency scenarios
  python batch_runner.py --sweep arrival_dap=30,45,60              # aphid arrival date
  python batch_runner.py --sweep walk_base=0.005,0.01,0.02,0.05    # baseline walking rate

Sweepable parameters: h, kvar, days, init, rounds, r, M, K
Requires only the Python standard library (no tkinter / Pillow needed).
"""

import argparse
import csv
import importlib.util
import math
import os
import random
import statistics as st
import sys
import types


# ── Load the simulation module without tkinter / Pillow ─────────────────────
def load_simulation(path):
    """Import the GUI simulation file with stand-in GUI modules."""
    for name in ["tkinter", "tkinter.ttk", "tkinter.filedialog", "PIL", "PIL.ImageGrab"]:
        if name not in sys.modules or getattr(sys.modules[name], "_is_stub", False):
            mod = types.ModuleType(name)
            mod._is_stub = True
            sys.modules[name] = mod
    tk = sys.modules["tkinter"]
    if getattr(tk, "_is_stub", False):
        tk.ttk = sys.modules["tkinter.ttk"]
        tk.filedialog = sys.modules["tkinter.filedialog"]
    if getattr(sys.modules["PIL"], "_is_stub", False):
        sys.modules["PIL"].ImageGrab = sys.modules["PIL.ImageGrab"]

    spec = importlib.util.spec_from_file_location("field_sim", path)
    sim = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(sim)
    return sim


class _NullGUI:
    """Absorbs every GUI call (canvas updates, root.after, ...)."""
    def __getattr__(self, _name):
        return lambda *a, **k: None


def contact_probability(dap, start, full):
    """Share of plants touched at day `dap` after planting (same rule as v5.5)."""
    if dap < start:
        return 0.0
    if dap >= full:
        return 1.0
    return (dap - start) / float(full - start)


# ── One Monte Carlo run ──────────────────────────────────────────────────────
def run_once(sim, p, seed):
    """Run one season; return per-round lists for both fields."""
    random.seed(seed)

    s = object.__new__(sim.FieldSimulation)      # skip GUI __init__
    s.log_msg  = lambda _t: None
    s.root     = _NullGUI()
    s.ctrl_fc  = _NullGUI()
    s.robot_fc = _NullGUI()

    s.rows = max(1, int(p["width"]  / p["row_spacing"]))
    s.cols = max(1, int(p["length"] / p["plant_spacing"]))
    s.initial_infest = int(p["init"])
    s.insect_min, s.insect_max = int(p["insect_min"]), int(p["insect_max"])
    # Detachment: per-plant value from the per-foot value (unless given directly)
    if p.get("h_plant") is not None:
        s.h = float(p["h_plant"])
    else:
        s.h = 1.0 - (1.0 - float(p["h_ft"])) ** float(p["plant_spacing"])
    s.speed = 1
    # Walking (wingless) dispersal settings (v5.6+; ignored by older versions)
    for key in ("walk_base", "walk_crowd", "within_row", "cross_survival"):
        if p.get(key) is not None:
            setattr(s, key, float(p[key]))
    s.k_variation = float(p["kvar"])

    s._reset_sim_state()
    if hasattr(s, "_generate_K_map"):
        s._generate_K_map()
    s._place_shared_infestations()
    s._end_round = lambda: setattr(s, "running", False)   # robot pass ends here

    out = {"ctrl_plants": [], "robot_plants": [], "ctrl_insects": [],
           "robot_insects": [], "dropped": []}
    n_rounds = int(p["rounds"])
    for rd in range(n_rounds):
        # Robot pass over the whole robot field (boustrophedon)
        dap = int(p["arrival_dap"]) + rd * int(p["days"])   # day after planting of this pass
        s.contact_prob = contact_probability(dap, int(p["contact_start_dap"]),
                                             int(p["contact_full_dap"]))
        out.setdefault("contact_passes", 0)
        out.setdefault("full_contact_passes", 0)
        out["contact_passes"] += 1 if s.contact_prob > 0 else 0
        out["full_contact_passes"] += 1 if s.contact_prob >= 1 else 0
        s.row = s.col = 0
        s.direction = 1
        s.robot_insects = 0
        s.steps_since_infest = 0
        s.running = True
        before = set(s.robot_inf)
        while s.running:
            s.move()
        out["dropped"].append(sum(v for pos, v in s.robot_inf.items() if pos not in before))

        # Reproduction + natural dispersal in both fields
        # (after the last pass, the leftover days to reach season end are added)
        days = int(p["days"]) + (int(p.get("tail_days", 0)) if rd == n_rounds - 1 else 0)
        if days > 0:
            s._apply_daily_processes(s.ctrl_inf,  days, is_robot=False)
            s._apply_daily_processes(s.robot_inf, days, is_robot=True)

        # Damage index & cumulative aphid-days (v5.2+ simulation files)
        if hasattr(s, "cad_ctrl"):
            cs = s._count_plants_by_status(s.ctrl_inf, s.cad_ctrl)
            rs = s._count_plants_by_status(s.robot_inf, s.cad_robot)
            for key, field_status in (("ctrl", cs), ("robot", rs)):
                out.setdefault(key + "_di", []).append(field_status["damage_index"])
                out.setdefault(key + "_cad_mean", []).append(field_status["cad_mean"])
                out.setdefault(key + "_cad_eil", []).append(field_status["cad_over_eil"])
                for rating, name in enumerate(("white", "green", "yellow", "red", "purple")):
                    out.setdefault("%s_r%d" % (key, rating), []).append(field_status[name])

        out["ctrl_plants"].append(sum(1 for v in s.ctrl_inf.values() if v > 0))
        out["robot_plants"].append(sum(1 for v in s.robot_inf.values() if v > 0))
        out["ctrl_insects"].append(sum(s.ctrl_inf.values()))
        out["robot_insects"].append(sum(s.robot_inf.values()))
    return out


# ── Statistics helpers ───────────────────────────────────────────────────────
def mean_sd(xs):
    return st.mean(xs), (st.stdev(xs) if len(xs) > 1 else 0.0)


def ci95(xs):
    """Mean and 95 % confidence interval (normal approximation)."""
    m, sd = mean_sd(xs)
    half = 1.96 * sd / math.sqrt(len(xs)) if len(xs) > 1 else 0.0
    return m, m - half, m + half


# ── Batch over Monte Carlo runs ──────────────────────────────────────────────
def run_batch(sim, p, seed0):
    runs = [run_once(sim, p, seed0 + i) for i in range(int(p["runs"]))]
    rows = []
    for rd in range(int(p["rounds"])):
        cp = [r["ctrl_plants"][rd]   for r in runs]
        rp = [r["robot_plants"][rd]  for r in runs]
        ci = [r["ctrl_insects"][rd]  for r in runs]
        ri = [r["robot_insects"][rd] for r in runs]
        # Paired differences: both fields share the same start & K map in each run
        dp = [b - a for a, b in zip(cp, rp)]
        di = [b - a for a, b in zip(ci, ri)]
        day = (rd + 1) * int(p["days"])
        if rd == int(p["rounds"]) - 1:
            day += int(p.get("tail_days", 0))
        row = {
            "round": rd + 1,
            "day": day,                                          # days since aphid arrival
            "dap": int(p.get("arrival_dap", 0)) + day,           # days after planting
            "contact_share_at_pass": contact_probability(
                int(p.get("arrival_dap", 0)) + rd * int(p["days"]),
                int(p.get("contact_start_dap", 0)), int(p.get("contact_full_dap", 0))),
            "ctrl_plants_mean":  mean_sd(cp)[0], "ctrl_plants_sd":  mean_sd(cp)[1],
            "robot_plants_mean": mean_sd(rp)[0], "robot_plants_sd": mean_sd(rp)[1],
            "ctrl_insects_mean":  mean_sd(ci)[0], "ctrl_insects_sd":  mean_sd(ci)[1],
            "robot_insects_mean": mean_sd(ri)[0], "robot_insects_sd": mean_sd(ri)[1],
        }
        m, lo, hi = ci95(dp)
        row.update(diff_plants_mean=m, diff_plants_ci_low=lo, diff_plants_ci_high=hi)
        m, lo, hi = ci95(di)
        row.update(diff_insects_mean=m, diff_insects_ci_low=lo, diff_insects_ci_high=hi)
        row["insect_ratio_robot_over_ctrl"] = (
            row["robot_insects_mean"] / row["ctrl_insects_mean"]
            if row["ctrl_insects_mean"] > 0 else float("nan"))
        row["mean_dropped_by_robot"] = st.mean(r["dropped"][rd] for r in runs)
        if "ctrl_di" in runs[0]:
            for key in ("ctrl", "robot"):
                row[key + "_damage_index_mean"] = st.mean(r[key + "_di"][rd] for r in runs)
                row[key + "_cad_per_plant_mean"] = st.mean(r[key + "_cad_mean"][rd] for r in runs)
                row[key + "_plants_over_EIL_cad_mean"] = st.mean(r[key + "_cad_eil"][rd] for r in runs)
                for rating in range(5):
                    row["%s_rating%d_plants_mean" % (key, rating)] = st.mean(
                        r["%s_r%d" % (key, rating)][rd] for r in runs)
            m, lo, hi = ci95([r["robot_di"][rd] - r["ctrl_di"][rd] for r in runs])
            row.update(diff_DI_mean=m, diff_DI_ci_low=lo, diff_DI_ci_high=hi)
        rows.append(row)
    return rows, runs


# ── Command line ─────────────────────────────────────────────────────────────
SWEEPABLE = {"walk_base": float, "walk_crowd": float, "within_row": float, "cross_survival": float,
             "arrival_dap": int, "contact_start_dap": int, "contact_full_dap": int,
             "season_end_dap": int, "h_ft": float, "h_plant": float, "plant_spacing": float, "kvar": float, "days": int, "init": int, "rounds": int,
             "r": float, "M": float, "K": float}


def parse_args():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser(description="Headless Monte Carlo runner for FieldSimulation.")
    ap.add_argument("--sim", default=os.path.join(here, "FieldSimulation_v5_6.py"),
                    help="path to the simulation .py file (default: FieldSimulation_v5_6.py next to this script)")
    ap.add_argument("--runs", type=int, default=200, help="Monte Carlo runs per setting (default 200)")
    ap.add_argument("--rounds", type=int, default=15, help="robot passes per season (default 15)")
    ap.add_argument("--days", type=int, default=3, help="days between robot passes (default 3)")
    ap.add_argument("--season-days", type=int, default=None,
                    help="fix the season length in days instead of using the timeline "
                         "(season end − aphid arrival); rounds = season // days, leftover days "
                         "are simulated after the last pass")
    ap.add_argument("--length", type=float, default=50, help="field length, ft (default 50)")
    ap.add_argument("--width", type=float, default=50, help="field width, ft (default 50)")
    ap.add_argument("--row-spacing", type=float, default=2.5, help="ft (default 2.5)")
    ap.add_argument("--plant-spacing", type=float, default=0.17, help="ft (default 0.17 ≈ 6 plants/ft)")
    ap.add_argument("--init", type=int, default=30, help="initial infested plants (default 30)")
    ap.add_argument("--insect-min", type=int, default=100, help="(default 100)")
    ap.add_argument("--insect-max", type=int, default=1000, help="(default 1000)")
    ap.add_argument("--arrival-dap", type=int, default=30,
                    help="day after planting the aphids arrive; the simulation starts here (default 30 ≈ V3)")
    ap.add_argument("--contact-start-dap", type=int, default=49,
                    help="day after planting the robot starts touching plants (default 49 ≈ V8)")
    ap.add_argument("--contact-full-dap", type=int, default=72,
                    help="day after planting the robot touches every plant (default 72 ≈ canopy closure, 30-in. rows)")
    ap.add_argument("--season-end-dap", type=int, default=104,
                    help="day after planting the season ends (default 104 ≈ R6.5)")
    ap.add_argument("--h-ft", type=float, default=0.36,
                    help="robot detachment probability per foot of travel (default 0.36)")
    ap.add_argument("--h-plant", type=float, default=None,
                    help="per-plant detachment probability; overrides --h-ft (for reproducing old runs)")
    ap.add_argument("--walk-base", type=float, default=0.01,
                    help="share of aphids walking off every infested plant per day (default 0.01)")
    ap.add_argument("--walk-crowd", type=float, default=0.02,
                    help="extra daily walking share when N/K >= 0.7 (default 0.02)")
    ap.add_argument("--within-row", type=float, default=2.0 / 3.0,
                    help="share of walkers going to same-row neighbours (default 2/3)")
    ap.add_argument("--cross-survival", type=float, default=1.0,
                    help="share of between-row walkers surviving the bare soil (default 1.0)")
    ap.add_argument("--kvar", type=float, default=20, help="per-plant K variation, ±%% (default 20)")
    ap.add_argument("--seed", type=int, default=1, help="base random seed (default 1)")
    ap.add_argument("--sweep", default=None,
                    help="one parameter to vary, e.g. h_ft=0.1,0.2,0.36  (sweepable: %s)" % ", ".join(SWEEPABLE))
    ap.add_argument("--out", default="batch_results.csv", help="summary CSV (default batch_results.csv)")
    ap.add_argument("--per-run-csv", default=None, help="optional CSV with every run's final-round values")
    return ap.parse_args()


def main():
    a = parse_args()
    sim = load_simulation(a.sim)
    base = {"runs": a.runs, "rounds": a.rounds, "days": a.days, "length": a.length,
            "width": a.width, "row_spacing": a.row_spacing, "plant_spacing": a.plant_spacing,
            "init": a.init, "insect_min": a.insect_min, "insect_max": a.insect_max,
            "h_ft": a.h_ft, "h_plant": a.h_plant, "kvar": a.kvar, "arrival_dap": a.arrival_dap,
            "walk_base": a.walk_base, "walk_crowd": a.walk_crowd,
            "within_row": a.within_row, "cross_survival": a.cross_survival,
            "contact_start_dap": a.contact_start_dap, "contact_full_dap": a.contact_full_dap,
            "season_end_dap": a.season_end_dap}

    if a.sweep:
        name, _, vals = a.sweep.partition("=")
        name = name.strip()
        if name not in SWEEPABLE or not vals:
            sys.exit("--sweep must look like h_ft=0.1,0.2 ; sweepable: " + ", ".join(SWEEPABLE))
        values = [SWEEPABLE[name](v) for v in vals.split(",")]
        if name == "rounds":
            sys.exit("rounds follow from the season length and --days; sweep days instead")
    else:
        name, values = "none", [None]

    defaults = {g: getattr(sim, g) for g in ("r", "M", "K")}
    summary_rows, per_run_rows = [], []

    for v in values:
        p = dict(base)
        for g, val in defaults.items():          # reset module-level biology
            setattr(sim, g, val)
        if name in ("r", "M", "K"):
            setattr(sim, name, v)                # module-level constant
        elif name != "none":
            p[name] = v

        # Season length: --season-days, or the timeline (season end − aphid arrival)
        season = a.season_days or (int(p["season_end_dap"]) - int(p["arrival_dap"]))
        if season <= 0:
            sys.exit("season end must be later than aphid arrival")
        d = max(1, int(p["days"]))
        p["rounds"] = max(1, season // d)
        p["tail_days"] = season - p["rounds"] * d

        rows, runs = run_batch(sim, p, a.seed)
        for row in rows:
            summary_rows.append({"sweep_param": name, "sweep_value": v, **row})
        for i, rn in enumerate(runs):
            per_run_rows.append({"sweep_param": name, "sweep_value": v, "run": i + 1,
                                 "seed": a.seed + i,
                                 "ctrl_plants": rn["ctrl_plants"][-1],
                                 "robot_plants": rn["robot_plants"][-1],
                                 "ctrl_insects": round(rn["ctrl_insects"][-1], 1),
                                 "robot_insects": round(rn["robot_insects"][-1], 1),
                                 "total_dropped": round(sum(rn["dropped"]), 1)})

        last = rows[-1]
        tag = "" if name == "none" else "%s=%s  " % (name, v)
        tag += "passes=%d (touching %d, full %d)  " % (p["rounds"], runs[0]["contact_passes"],
                                                        runs[0]["full_contact_passes"])
        print("%sday %d after planting (%d runs): infested plants %.1f (ctrl) vs %.1f (robot), "
              "diff %+.1f [95%% CI %+.1f, %+.1f] | insects ratio %.2f"
              % (tag, last["dap"], p["runs"], last["ctrl_plants_mean"], last["robot_plants_mean"],
                 last["diff_plants_mean"], last["diff_plants_ci_low"], last["diff_plants_ci_high"],
                 last["insect_ratio_robot_over_ctrl"]))
        if "ctrl_damage_index_mean" in last:
            print("%s  damage index %.1f%% (ctrl) vs %.1f%% (robot) | plants over EIL (CAD > 5,560): %.1f vs %.1f"
                  % (" " * len(tag), last["ctrl_damage_index_mean"], last["robot_damage_index_mean"],
                     last["ctrl_plants_over_EIL_cad_mean"], last["robot_plants_over_EIL_cad_mean"]))

    for g, val in defaults.items():
        setattr(sim, g, val)

    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        for row in summary_rows:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in row.items()})
    print("Summary saved to", os.path.abspath(a.out))

    if a.per_run_csv:
        with open(a.per_run_csv, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(per_run_rows[0].keys()))
            w.writeheader()
            w.writerows(per_run_rows)
        print("Per-run results saved to", os.path.abspath(a.per_run_csv))


if __name__ == "__main__":
    main()
