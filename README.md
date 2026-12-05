# Computational companion

## [Open the interactive paired-field demo →](https://peschelgroup.github.io/ground-robot-insect-transport/)

Start two soybean fields with the same aphids on the same plants. Change the aphid arrival day and robot pass interval, then play or scrub through the season to compare the fields. The demo runs in your browser and shows infestation maps, aphid counts, and cumulative exposure.

This repository accompanies *On the Transport of Insects by Ground Robots in Agricultural Row Crops* by Maynard Ceballos Feliz and Joshua M. Peschel, Iowa State University.

## [Code, settings, and results](study/)

- [Reproduction instructions](study/README.md) for the paired-field simulations and weekly-pass trajectories.
- [Corrected simulation code](study/FieldSimulation_v5_6_corrected.py), [batch runner](study/batch_runner.py), and [scenario settings and seeds](study/run_details.json).
- [Per-run results](study/per_run_results.csv), [scenario summaries](study/scenario_comparison.csv), and [weekly-pass time series](study/daily_summary.csv).
- [Manuscript figures and trajectory data](study/).

The browser demo uses a smaller field and simplified rules to illustrate the paired comparison. Its counts are illustrative. The study files contain the simulations and archived outputs used for the manuscript.

## What the study modeled

A ground robot moving through crop rows can contact plants, collect insects, and release them farther along its route. The study used a spatial model of soybean aphid growth and dispersal to compare fields with and without robot traffic. Each simulation pair shared the same starting infestation and plant parameters. The study evaluated three aphid arrival dates and four robot pass intervals, with 200 paired simulations per scenario.

## Results

- Robot traffic increased infestation extent and aphid abundance in all 12 modeled scenarios.
- With weekly passes and aphid arrival 30 days after planting, the robot field had about twice as many infested plants, 18% more aphids, and 7% more cumulative aphid-days per plant than the control.
