# mu-PBWT2 benchmark workflows

- The workflows reproduce the experiments of the paper; the defaults are the paper values, but sizes, chromosomes, seed, threads, repetitions, memory cap and tools can be changed in the config
- One Snakemake workflow per folder, each runs standalone and from nothing
- Folder layout: `config/config.yaml`, `workflow/{Snakefile,rules,scripts,envs}`, `README.md`
- Anything missing (panels, queries, tool binaries, indexes, baseline runs) is created; existing files at the same paths are reused
- Intermediate files (downloaded VCFs, simulated pools) are temporary

## Workflows

Main:
- `panel_scaling`: four 1000 Genomes chromosomes
- `query_scaling`: 150k-haplotype panel, increasing queries
- `scale_stress`: panels of 50k, 200k and 599k haplotypes

Additional:
- `thr_sweep`: jump threshold of mode 0
- `ablation`: `--thr=0` and `--thr=2147483647`
- `cpu_time`: wall-clock and CPU time
- `memory_stats`: memory per index component
- `pbwt_shard`: PBWT with sharded queries
- `rss_cap`: failing cases under an RSS watchdog

Data only:
- `data_1kgp`: download and split of 1000 Genomes
- `data_simulated`: stdpopsim panels and query sets

## Configuration

- Global `config.yaml`: every non-empty value overrides the same key in all workflows
- Paths: `data_dir`, `work_dir`, `results_dir`, `tools_dir`
- `threads`, `reps`
- `mem_cap_gb`: maximum RAM; steps run under `ulimit -v` and rules declare `mem_gb`
- `tools.<name>.{exe,repo,ref}`: `exe` used if it exists, otherwise cloned at `ref` and built
- `data`: `1kgp`, `stdpopsim`, `query_scaling`, `scale_stress` (defaults are the paper values)
- Additional workflows reuse main results when `index_dir`, `query_index_dir` and `bench_dir` point to them

## Commands

From this folder (`-d` sets the experiment folder), `-n` for a dry run. `--cores` equal to `threads`, `mem_gb` equal to `mem_cap_gb`.

```shell
snakemake -s panel_scaling/workflow/Snakefile -d panel_scaling --cores 12 --resources mem_gb=14 --use-conda
snakemake -s query_scaling/workflow/Snakefile -d query_scaling --cores 12 --resources mem_gb=14 --use-conda
snakemake -s scale_stress/workflow/Snakefile -d scale_stress --cores 12 --resources mem_gb=14 --use-conda
snakemake -s thr_sweep/workflow/Snakefile -d thr_sweep --cores 12 --resources mem_gb=14 --use-conda
snakemake -s ablation/workflow/Snakefile -d ablation --cores 12 --resources mem_gb=14 --use-conda
snakemake -s cpu_time/workflow/Snakefile -d cpu_time --cores 12 --resources mem_gb=14 --use-conda
snakemake -s memory_stats/workflow/Snakefile -d memory_stats --cores 12 --resources mem_gb=14 --use-conda
snakemake -s pbwt_shard/workflow/Snakefile -d pbwt_shard --cores 12 --resources mem_gb=14 --use-conda
snakemake -s rss_cap/workflow/Snakefile -d rss_cap --cores 12 --resources mem_gb=14 --use-conda
snakemake -s data_1kgp/workflow/Snakefile -d data_1kgp --cores 1 --resources mem_gb=14 --use-conda
snakemake -s data_simulated/workflow/Snakefile -d data_simulated --cores 1 --resources mem_gb=14 --use-conda
```

## Requirements

- Snakemake 9, conda, git, GNU time (`/usr/bin/time`)
