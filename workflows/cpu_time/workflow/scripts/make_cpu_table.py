import csv
import re

cfg = snakemake.config
REPS = range(1, int(cfg["reps"]) + 1)
CASES = cfg["cpu_time"]["cases"]
TOOLS = [("mode0", "\\tool{} mode 0"), ("mode0_V", "\\tool{} scan-view"), ("mode3", "\\tool{} mode 3"),
         ("mupbwt_cpp", "\\oldtool{}"), ("pbml", "PBML"), ("pbwt_durbin", "PBWT")]


def parse(path):
    t = open(path).read()
    e = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([0-9:.]+)", t).group(1)
    p = [float(x) for x in e.split(":")]
    wall = p[-1] + 60 * p[-2] + (3600 * p[-3] if len(p) == 3 else 0)
    cpu = float(re.search(r"User time \(seconds\): ([0-9.]+)", t).group(1)) + float(re.search(r"System time \(seconds\): ([0-9.]+)", t).group(1))
    return wall, cpu, "Exit status: 0" in t


def measure(bench, stem):
    vals = []
    for r in REPS:
        try:
            w, c, ok = parse(f"{bench}/{stem}_rep{r}.timev")
        except (OSError, AttributeError):
            return None
        if not ok:
            return None
        vals.append((w, c))
    n = len(vals)
    return sum(v[0] for v in vals) / n, sum(v[1] for v in vals) / n


rows = []
for key, case in CASES.items():
    for stem, name in TOOLS:
        m = measure(case["bench_dir"], stem)
        rows.append((case["label"], stem, name, m))

with open(snakemake.output.csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["case", "tool", "wall_s", "cpu_s", "cpu_over_wall"])
    for c, t, tn, m in rows:
        w.writerow([c, t] + (["fail"] * 3 if m is None else ["%.1f" % m[0], "%.1f" % m[1], ("%.2f" % (m[1] / m[0]) if m[0] > 0 else "")]))

with open(snakemake.output.tex, "w") as f:
    f.write("\\begin{table*}[!t]\n  \\centering\n  \\caption{Wall-clock time and CPU time (s) of each tool (mean of three runs). \\tool{} and \\oldtool{} use 12 threads, PBML queries use 12 threads, and PBWT is single-threaded, so its CPU time equals its wall-clock time. ``fail'': the run exceeded the 14GB memory cap.}\n  \\label{tab:cpu}\n")
    f.write("  \\begin{tabular}{l" + "rr" * len(TOOLS) + "}\n    Case & " + " & ".join("\\multicolumn{2}{c}{%s}" % tn for _, tn in TOOLS) + " \\\\\n")
    f.write("     & " + " & ".join("wall & CPU" for _ in TOOLS) + " \\\\\n    \\midrule\n")
    for case in CASES.values():
        cells = []
        for c, t, tn, m in rows:
            if c == case["label"]:
                cells.append("\\multicolumn{2}{c}{fail}" if m is None else "%.1f & %.0f" % m)
        f.write("    %s & %s \\\\\n" % (case["label"], " & ".join(cells)))
    f.write("  \\end{tabular}\n\\end{table*}\n")
