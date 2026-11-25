# data_1kgp

Inputs of the paper's "1000 Genomes Project experiment".

- Downloads the 1000 Genomes phase 3 VCF of each chromosome in `data.1kgp.chromosomes`
- Keeps bi-allelic SNPs; first `panel_individuals` are the panel, next `query_individuals` the queries
- Output: `<out_dir>/panel_scaling/resources/input/<chr>/panel_<chr>.bcf` and `queries_<chr>_500.bcf`

```shell
cd data_1kgp
snakemake -s workflow/Snakefile --cores 1 --resources mem_gb=14 --use-conda
```
