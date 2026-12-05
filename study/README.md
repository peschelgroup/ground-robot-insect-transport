# Ground Robot Insect Transport

Computational materials for **On the Transport of Insects by Ground Robots in Agricultural Row Crops**, by Maynard Ceballos Feliz and Joshua M. Peschel.

The study uses paired Monte Carlo simulations to compare soybean fields with and without robot traffic. Soybean aphids provide the case study for insect transport by ground phenotyping robots.

[Project overview and interactive demo](../README.md)

## Contents

- `FieldSimulation_v5_6_corrected.py`: model used for the journal article results.
- `FieldSimulation_v5_6_original.py`: original simulation retained for comparison.
- `batch_runner.py`: original command-line simulation runner, used with an explicit simulation filename.
- `run_study.py`: portable driver for verification and reproduction of all main scenarios with both code versions.
- `per_run_results.csv`: final outcomes from all 4,800 paired-field replicates, including 2,400 corrected-model replicates and 2,400 original-model replicates.
- `scenario_comparison.csv`: means, paired differences, approximate 95% confidence intervals, and original-versus-corrected comparisons.
- `run_details.json`: parameters, seeds, source hashes, and verification records for the archived results.
- `retain_daily_trajectories.py` regenerates the daily trajectories for weekly passes.
- `daily_per_replicate.csv` and `daily_summary.csv` contain the weekly-pass trajectories and summaries used for Figure 4.
- `verification.json` records the endpoint comparisons for the 600 weekly-pass replicates.
- `Figure_1.pdf` through `Figure_5.pdf` are the figures used in the manuscript.

## Reproduce the results

Use Python 3.12 for reproduction. The archived results were generated with Python 3.12.14, and the trajectory script checks for exact equality with those results. The batch evaluation uses the Python standard library. The graphical simulation additionally requires Tkinter and Pillow, but the batch runner supplies stand-in graphical modules and does not require them.

Run the verification checks:

```sh
python3.12 run_study.py --check-only
```

Reproduce all 12 scenarios, with 200 replicates per scenario and code version:

```sh
python3.12 run_study.py
```

New results are written to `rerun_results/`, preserving the archived results in the repository root. The study crosses aphid arrival at 30, 45, and 60 days after planting with pass intervals of 3, 7, 14, and 28 days. All seasons end at 104 days after planting. Seeds are 1 through 200.

To run one corrected-model scenario:

```sh
python3.12 batch_runner.py --sim FieldSimulation_v5_6_corrected.py --runs 200 --seed 1 --arrival-dap 30 --days 7 --out corrected_summary.csv --per-run-csv corrected_runs.csv
```

To reproduce the weekly-pass trajectories without overwriting the archive:

```sh
python3.12 retain_daily_trajectories.py
```

The script writes to `rerun_daily_results/` and compares its final values against the archived corrected results.

## Corrected model

Two calculations differ from the original simulation:

1. Collection transfers exactly the amount removed from the donor plant to the robot. The collected amount is `min(max(1, 0.01*N), max(0, N-1))`. A donor with one or fewer aphids contributes nothing and retains its existing population.
2. Populations below 0.5 aphids are removed at the end of every biological day, after exposure accumulation, rather than at the end of each interval between passes.

All other transport and biological rules remain unchanged. In particular, release uses a separate declining probability `h*(1-h)**k` at each eligible plant. It is not a normalized distribution of first release distance. Each pass begins with an empty robot load.

## Reading the results

`ctrl` denotes the field without robot traffic and `robot` denotes the field with robot traffic. Effects are robot minus control. The fields share starting populations, infestation locations, and plant-specific density parameters within each replicate. Subsequent natural-dispersal draws are sampled separately. Original and corrected versions use the same starting seeds, but later random draws can differ as events change.

Outcomes include infested plants, total aphid abundance, the population-based damage index (`di`), mean cumulative aphid-days per plant (`cad_mean`), and the number of plants above 5,560 cumulative aphid-days (`cad_eil`). Confidence intervals use the normal approximation for paired differences. Both corrections were applied together, so the comparison does not isolate their individual contributions. The study does not directly predict yield loss.

For weekly passes and aphid arrival at day 30, the corrected robot field had a mean of 2,881.845 infested plants compared with 1,430.930 in the control, 18.407% more aphids, and 7.031% more mean cumulative aphid-days per plant.

## Scope

The archived corrected results cover the 12 main scenarios. They do not include a rerun of the earlier walking-rate sensitivity analysis.
