# query_scaling

Paper: Results, "Query-size scaling experiment on simulated data".

- One 150k-haplotype simulated panel, increasing number of queries (`data.query_scaling.query_sizes`)
- Tools: mupbwt-c (modes 0-3, `-U`, `-V`), muPBWT, PBML, PBWT
- Output: `<results_dir>/query_scaling/results/`

```shell
cd query_scaling
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
