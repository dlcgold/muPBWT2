# cpu_time

Revision experiment: CPU time next to the wall-clock times of the Results experiments.

- Wall-clock and CPU time of mode 0, scan-view, mode 3, muPBWT, PBML and PBWT
- Output: `tables/cpu_time.tex`, `tables/cpu_time.csv`

```shell
cd cpu_time
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
