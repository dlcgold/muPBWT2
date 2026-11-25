# μ-PBWT2 (mupbwt2)

A high-performance C implementation of the μ-PBWT2 for extremely fast and memory-efficient haplotype matching.

## Compilation

Clone the repository with `--recursive` to fetch the `klib` and `htslib` submodules:

```bash
git clone --recursive https://github.com/dlcgold/mupbwt-c.git
cd mupbwt-c
```

If you already cloned without it, run `git submodule update --init --recursive`. Then build htslib:

```bash
cd htslib
autoreconf -i
./configure
make
cd ..
```

Compile:

```bash
make
```

This will generate the `bin/mupbwt2` executable.

---

## 1. Indexing (`mupbwt2 index`)

**Usage:**

```bash
./bin/mupbwt2 index -i <reference.vcf/bcf> -o <output_index.ser>
```

**Arguments:**

- `-i, --input`: Path to the input reference panel (VCF, BCF, or VCF.gz format).
- `-o, --output`: Path to the index.

**Example:**

```bash
./bin/mupbwt2 index -i reference_panel.bcf -o index.ser
```

---

## 2. Querying (`mupbwt2 query`)

**Usage:**

```bash
./bin/mupbwt2 query -i <index.ser> -q <query.vcf/bcf> -t <threads> -m <mode> > matches.txt
```

**Arguments:**

- `-i, --input`: Path to the index.
- `-q, --query`: Path to the query panel (VCF, BCF, or VCF.gz format).
- `-t, --threads`: Number of threads (Default: 1).
- `-m, --mode`: Execution mode for memory management (Default: 0). See the table below.
- `-T, --thr`: Distance threshold value to select if backward scan PBWT or use divergence arrays, when computing len values in mode 0
- `-U, --unordered`: Mode 0 only. Print matches as each query finishes instead of in query order (Default: off, ordered).
- `-V, --scan-view`: Mode 0 only. Build a flat per-column run index after loading and use it for run lookups, FL and the backward LF walk. Same output, faster, with slightly more memory (Default: off).

### Memory Modes (`-m`)

The `-m` flag dictates how the tool handles the reference index and the query panel in memory:

| Mode    | Configuration                   | Description                                                                                  | Best For                                                                  |
| :------ | :------------------------------ | :------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------ |
| **`0`** | **Full in RAM** _(Default)_     | Loads both the μ-PBWT2 index and the query panel into RAM before computation.                 | Maximum speed. Use when server RAM easily exceeds the dataset size.       |
| **`1`** | **Index Online** (Query in RAM) | Streams the μ-PBWT2 index from disk sequentially while keeping the entire query panel in RAM. | Huge reference panels where the μ-PBWT2 index exceeds available RAM.       |
| **`2`** | **Query Online** (Index in RAM) | Load the μ-PBWT2 index in RAM but streams the query panel sequentially from disk.             | Massive query batches that would otherwise cause memory overflow.         |
| **`3`** | **Full Online**                 | Streams both the μ-PBWT2 index and the query panel from disk simultaneously.                  | Environments with extremely strict memory limits. (Heaviest on Disk I/O). |

**Examples:**

_Run with maximum performance (Full RAM, 16 threads):_

```bash
./bin/mupbwt2 query -i index.ser -q queries.bcf -t 16 -m 0 > results_std.txt
```

_Run with limited RAM for a massive reference index (μ-PBWT2 streaming, 16 threads):_

```bash
./bin/mupbwt2 query -i index.ser -q queries.bcf -t 16 -m 1 > results_m.txt
```

Results with a reference panel of 150K haplotypes and 1M sites. Index size 400Mb:
![query_benchmark_log.png](query_benchmark_log.png)

---

## 3. Statistics (`mupbwt2 stats`)

Loads an index and prints a breakdown of its in-memory size (per-component bytes, number of runs, etc.).

**Usage:**

```bash
./bin/mupbwt2 stats -i <index.ser> -t <threads>
```

**Arguments:**

- `-i, --input`: Path to the index.
- `-t, --threads`: Number of threads (Default: 1).
