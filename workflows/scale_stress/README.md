# scale_stress

Paper: Results, "Large-scale simulated data experiment".

- Simulated panels of 50k, 200k and 599k haplotypes (`data.scale_stress.panel_sizes`), 1000 query haplotypes
- Tools: mupbwt-c (modes 0-3, `-U`, `-V`), muPBWT, PBML, PBWT
- Output: `<results_dir>/scale_stress/results/`

```shell
cd scale_stress
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
