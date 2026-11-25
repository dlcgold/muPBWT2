# ablation

Revision experiment: absolute times of the threshold ablation, complementing "Threshold tuning".

- Mode 0 with `--thr=0` and `--thr=2147483647`, 3 runs each
- Table compares them with default mode 0, scan-view and muPBWT (from `bench_dir`)
- Output: `tables/ablation.tex`, `tables/ablation.csv`

```shell
cd ablation
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
