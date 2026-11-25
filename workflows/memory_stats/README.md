# memory_stats

Revision experiment: which index component takes the memory reported in the Results experiments.

- `mupbwt stats` on the index of each case
- Memory per component and run statistics
- Output: `tables/memory_components.tex`, `tables/rho_stats.tex` and `.csv`

```shell
cd memory_stats
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
