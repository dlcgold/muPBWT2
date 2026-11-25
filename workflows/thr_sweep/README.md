# thr_sweep

Paper: Results, "Threshold tuning" (threshold sweep figure).

- Mode 0 of mupbwt-c for each threshold in the config, on each case
- Computes the regret of every threshold against the best one
- Output: `results/thr_sweep/` (`sweep_results.csv`, `sweep_analysis.md`, `sweep_raw_times.png`, `sweep_regret.png`)

```shell
cd thr_sweep
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
