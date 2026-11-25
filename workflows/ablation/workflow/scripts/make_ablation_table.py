import csv
import re
import statistics as st

cfg = snakemake.config
REPS = range(1, int(cfg["reps"]) + 1)
CASES = cfg["ablation"]["cases"]
OWN = snakemake.params.out_dir


def parse(path):
    t = open(path).read()
    e = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([0-9:.]+)", t).group(1)
    p = [float(x) for x in e.split(":")]
    wall = p[-1] + 60 * p[-2] + (3600 * p[-3] if len(p) == 3 else 0)
    cpu = float(re.search(r"User time \(seconds\): ([0-9.]+)", t).group(1)) + float(re.search(r"System time \(seconds\): ([0-9.]+)", t).group(1))
    rss = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1)) / 1e6
    ok = "Exit status: 0" in t
    return wall, cpu, rss, ok


def runs(pattern):
    reps = []
    for r in REPS:
        try:
            w, c, rss, ok = parse(pattern % r)
        except (OSError, AttributeError):
            return None
        if not ok:
            return None
        reps.append((w, c, rss))
    return reps


ROWS = [
    ("mu-PBWT", "{bench}/mupbwt_cpp_rep%d.timev"),
    ("Mode 0, xi=0 (backward walk only)", OWN + "/{case}_xi0_rep%d.timev"),
    ("Mode 0, xi=60 (default)", "{bench}/mode0_rep%d.timev"),
    ("Mode 0, xi=inf (new algorithm only)", OWN + "/{case}_xiinf_rep%d.timev"),
    ("Mode 0, scan-view", "{bench}/mode0_V_rep%d.timev"),
]


def mean_sd(v):
    return st.mean(v), (st.stdev(v) if len(v) > 1 else 0.0)


out = []
for key, case in CASES.items():
    for rname, pattern in ROWS:
        reps = runs(pattern.format(bench=case["bench_dir"], case=key))
        out.append((case["label"], rname, None if reps is None else [mean_sd([x[i] for x in reps]) for i in range(3)]))

with open(snakemake.output.csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["case", "variant", "wall_s_mean", "wall_s_sd", "cpu_s_mean", "cpu_s_sd", "rss_GB_mean", "rss_GB_sd"])
    for c, r, v in out:
        w.writerow([c, r] + (["fail"] * 6 if v is None else ["%.2f" % x for m in v for x in m]))

tex = {"mu-PBWT": "\\oldtool{}", "Mode 0, xi=0 (backward walk only)": "\\textit{Mode 0}, $\\xi=0$ (backward walk only)",
       "Mode 0, xi=60 (default)": "\\textit{Mode 0}, $\\xi=60$ (default)",
       "Mode 0, xi=inf (new algorithm only)": "\\textit{Mode 0}, $\\xi=\\infty$ (new algorithm only)",
       "Mode 0, scan-view": "\\textit{Mode 0}, scan-view"}
with open(snakemake.output.tex, "w") as f:
    f.write("\\begin{table*}[!t]\n  \\centering\n")
    f.write("  \\caption{Absolute query time, CPU time and peak memory of the \\textit{mode 0} configurations compared with \\oldtool{} (12 threads, mean of three runs). $\\xi=0$ always uses the backward LF-walk, as \\oldtool{} does, and $\\xi=\\infty$ always uses the $\\varPhi$-based computation; ``fail'' marks runs that exceeded the 14GB memory cap.}\n")
    f.write("  \\label{tab:ablation}\n  \\begin{tabular}{llrrr}\n    Case & Configuration & Wall time (s) & CPU time (s) & Peak RSS (GB) \\\\\n    \\midrule\n")
    last = None
    for c, r, v in out:
        if last is not None and c != last:
            f.write("    \\midrule\n")
        label = c if c != last else ""
        last = c
        if v is None:
            f.write("    %s & %s & \\multicolumn{3}{c}{fail} \\\\\n" % (label, tex[r]))
        else:
            f.write("    %s & %s & %.1f & %.0f & %.2f \\\\\n" % (label, tex[r], v[0][0], v[1][0], v[2][0]))
    f.write("  \\end{tabular}\n\\end{table*}\n")
for c, r, v in out:
    print(c, "|", r, "|", "fail" if v is None else "%.1f s  %.0f cpu  %.2f GB" % (v[0][0], v[1][0], v[2][0]))
