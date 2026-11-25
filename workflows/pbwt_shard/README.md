# pbwt_shard

Revision experiment: PBWT with the queries split in parallel parts, as a baseline for the Results comparisons.

- PBWT queries split in shards (`pbwt -subsample`), one `pbwt -matchDynamic` per shard in parallel, split time included
- Compared with the `baselines` of the config (PBWT, mode 0, scan-view, mode 3); remove an entry to skip it
- Output: `tables/pbwt_shard.tex`, `tables/pbwt_shard.csv`

```shell
cd pbwt_shard
snakemake -s workflow/Snakefile --cores 12 --resources mem_gb=14 --use-conda
```
