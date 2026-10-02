# MuPBWT-C (mupbwt2)

A high-performance C implementation of the MuPBWT for extremely fast and memory-efficient haplotype matching.

## Compilation

Dependencies:

```bash
git clone https://github.com/attractivechaos/klib.git

git clone --recursive https://github.com/samtools/htslib.git
cd htslib
./autogen.sh
./configure
make
```

Compile:

```bash
make
```

This will generate the `mupbwt` executable in your directory.

---

## 1. Indexing (`mupbwt index`)

**Usage:**

```bash
./mupbwt index -i <reference.vcf/bcf> -o <output_index.ser>
```

**Arguments:**

- `-i, --input`: Path to the input reference panel (VCF, BCF, or VCF.gz format).
- `-o, --output`: Path to the index.

**Example:**

```bash
./mupbwt index -i reference_panel.bcf -o index.ser
```

---

## 2. Querying (`mupbwt query`)

**Usage:**

```bash
./mupbwt query -i <index.ser> -q <query.vcf/bcf> -t <threads> -m <mode> > matches.txt
```

**Arguments:**

- `-i, --input`: Path to the index.
- `-q, --query`: Path to the query panel (VCF, BCF, or VCF.gz format).
- `-t, --threads`: Number of threads (Default: 1).
- `-m, --mode`: Execution mode for memory management (Default: 0). See the table below.
- `-T`, `--thr`: Distance threshold value to select if backward scan PBWT or use divergence arrays, when computing len values in mode 0

### Memory Modes (`-m`)

The `-m` flag dictates how the tool handles the reference index and the query panel in memory:

| Mode    | Configuration                   | Description                                                                                  | Best For                                                                  |
| :------ | :------------------------------ | :------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------ |
| **`0`** | **Full in RAM** _(Default)_     | Loads both the MuPBWT index and the query panel into RAM before computation.                 | Maximum speed. Use when server RAM easily exceeds the dataset size.       |
| **`1`** | **Index Online** (Query in RAM) | Streams the MuPBWT index from disk sequentially while keeping the entire query panel in RAM. | Huge reference panels where the MuPBWT index exceeds available RAM.       |
| **`2`** | **Query Online** (Index in RAM) | Load the MuPBWT index in RAM but streams the query panel sequentially from disk.             | Massive query batches that would otherwise cause memory overflow.         |
| **`3`** | **Full Online**                 | Streams both the MuPBWT index and the query panel from disk simultaneously.                  | Environments with extremely strict memory limits. (Heaviest on Disk I/O). |

**Examples:**

_Run with maximum performance (Full RAM, 16 threads):_

```bash
./mupbwt query -i index.ser -q queries.bcf -t 16 -m 0 > results_std.txt
```

_Run with limited RAM for a massive reference index (MuPBWT streaming, 16 threads):_

```bash
./mupbwt query -i index.ser -q queries.bcf -t 16 -m 1 > results_m.txt
```

Results with a reference panel of 150K haplotypes and 1M sites. Index size 400Mb:
![query_benchmark_log.png](query_benchmark_log.png)
