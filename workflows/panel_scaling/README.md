# panel_scaling

Paper: Results, "1000 Genomes Project experiment".

- Four 1000 Genomes chromosomes (`data.1kgp.chromosomes`), one query size
- Tools: mupbwt-c (modes 0-3, `-U`, `-V`), muPBWT, PBML, PBWT
- Output: `<results_dir>/panel_scaling/results/` (`query_metrics.csv`, `index_metrics.csv`, figures)

```shell
cd panel_scaling
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
