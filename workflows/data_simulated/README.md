# data_simulated

Inputs of the paper's "Query-size scaling" and "Large-scale simulated data" experiments.

- stdpopsim pools, bi-allelic SNPs, consecutive haplotype pairs become diploid individuals (all counts even)
- `query_scaling`: `panel_haplotypes` panel plus one query set per `query_sizes` entry
- `scale_stress`: `query_haplotypes` queries plus one panel per `panel_sizes` entry
- Output: `<out_dir>/query_scaling/resources/input/`, `<out_dir>/scale_stress/resources/input/`

```shell
cd data_simulated
snakemake -s workflow/Snakefile --cores 1 --resources mem_gb=14 --use-conda
```
