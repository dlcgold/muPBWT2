# rss_cap

Revision experiment: RSS-based memory limit for the cases that fail in the Results experiments.

- Cases above the memory cap re-run under an RSS watchdog (kills at `cap_gb`)
- Result in the `Watchdog status` line of each `.timev`
- Output: one `.timev` per case in `results/rss_cap/`

```shell
cd rss_cap
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
