import csv
import os

cfg = snakemake.config
OUT = cfg["out_dir"] + "/memory_stats"
DEST = os.path.dirname(snakemake.output.components)
PANELS = [(k, c["label"]) for k, c in cfg["memory_stats"]["cases"].items()]
MIB = 1048576.0

def load(k):
    d = {}
    for line in open(f"{OUT}/{k}.txt"):
        parts = line.strip().split(",")
        if len(parts) == 2:
            try:
                d[parts[0]] = float(parts[1])
            except ValueError:
                pass
    return d

data = {k: load(k) for k, _ in PANELS}

def comp(d):
    return {
        "Phi": d["phi_total"],
        "RLE run heads": d["columns_run_heads"],
        "RLE LF/FL": d["columns_lf_fl"],
        "Thresholds": d["columns_thresholds"],
        "PA/DA samples": d["columns_sample_begin_pa"] + d["columns_sample_begin_da"] + d["columns_sample_end_pa"],
        "Column headers": d["columns_struct"],
        "Index in memory": d["index_total"],
        "Scan-view table": d["scan_view"],
        "Index on disk": d["disk_bytes"],
    }

rows = list(comp(data[PANELS[0][0]]).keys())
with open(f"{DEST}/memory_components.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["component_MiB"] + [k for k, _ in PANELS])
    for r in rows:
        w.writerow([r] + ["%.1f" % (comp(data[k])[r] / MIB) for k, _ in PANELS])

SHOW = [(k, n) for k, n in PANELS if k in ("chr1", "chr20", "sim150k", "sim599k")]
with open(f"{DEST}/memory_components.tex", "w") as f:
    f.write("\\begin{table}[!t]\n  \\centering\n")
    f.write("  \\caption{Serialized and in-memory size (MiB) of each \\tool{} component, as reported by \\texttt{mupbwt stats}, on one real and one simulated panel family. ``Column headers'' are the per-column array headers kept in memory. The scan-view table is built after loading and is not part of the index file.}\n")
    f.write("  \\label{tab:components}\n  \\begin{tabular}{l" + "r" * len(SHOW) + "}\n")
    f.write("    Component & " + " & ".join(n for _, n in SHOW) + " \\\\\n    \\midrule\n")
    for r in rows:
        if r == "Index in memory":
            f.write("    \\midrule\n")
        f.write("    " + r + " & " + " & ".join("%.1f" % (comp(data[k])[r] / MIB) for k, _ in SHOW) + " \\\\\n")
    f.write("  \\end{tabular}\n\\end{table}\n")

with open(f"{DEST}/rho_stats.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["panel", "haplotypes", "sites", "rho", "rho_over_hw", "runs_per_column_mean", "runs_per_column_max",
                "phi_heads_per_row_mean", "phi_heads_per_row_max", "phi_tails_per_row_mean", "phi_tails_per_row_max"])
    for k, n in PANELS:
        d = data[k]
        w.writerow([n, int(d["haplotypes"]), int(d["sites"]), int(d["rho"]), "%.3e" % d["rho_over_hw"],
                    "%.2f" % d["runs_per_column_mean"], int(d["runs_per_column_max"]),
                    "%.2f" % d["phi_heads_per_row_mean"], int(d["phi_heads_per_row_max"]),
                    "%.2f" % d["phi_tails_per_row_mean"], int(d["phi_tails_per_row_max"])])

with open(f"{DEST}/rho_stats.tex", "w") as f:
    f.write("\\begin{table*}[!t]\n  \\centering\n")
    f.write("  \\caption{Run statistics of each panel: haplotypes $h$, sites $w$, total number of runs $\\rho$, compression ratio $\\rho/(hw)$, runs per column $r_k$ (mean and maximum), and run-boundary samples per row $r'_x$ (mean and maximum, heads).}\n")
    f.write("  \\label{tab:rho}\n  \\begin{tabular}{lrrrrrrrr}\n")
    f.write("    Panel & $h$ & $w$ & $\\rho$ & $\\rho/(hw)$ & mean $r_k$ & max $r_k$ & mean $r'_x$ & max $r'_x$ \\\\\n    \\midrule\n")
    for k, n in PANELS:
        d = data[k]
        f.write("    %s & \\num{%d} & \\num{%d} & \\num{%d} & \\num{%.2e} & %.1f & \\num{%d} & %.1f & \\num{%d} \\\\\n" % (
            n, d["haplotypes"], d["sites"], d["rho"], d["rho_over_hw"], d["runs_per_column_mean"],
            d["runs_per_column_max"], d["phi_heads_per_row_mean"], d["phi_heads_per_row_max"]))
    f.write("  \\end{tabular}\n\\end{table*}\n")
