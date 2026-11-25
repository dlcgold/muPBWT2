import csv
import re
import statistics as st

cfg = snakemake.config
REPS = range(1, int(cfg["reps"]) + 1)
N = int(cfg["pbwt_shard"]["shards"])
CASES = cfg["pbwt_shard"]["cases"]
OUT = cfg["out_dir"] + "/pbwt_shard"


def fmt(s):
    return s.replace("12 shards", f"{N} shards").replace("(12 sequential", f"({N} sequential")


def parse(path):
    t = open(path).read()
    e = re.search(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): ([0-9:.]+)", t).group(1).split(":")
    w = float(e[-1]) + 60 * float(e[-2]) + (3600 * float(e[-3]) if len(e) == 3 else 0)
    c = float(re.search(r"User time \(seconds\): ([0-9.]+)", t).group(1)) + float(re.search(r"System time \(seconds\): ([0-9.]+)", t).group(1))
    r = int(re.search(r"Maximum resident set size \(kbytes\): (\d+)", t).group(1)) / 1e6
    return w, c, r


def split_time(d):
    return st.mean(parse(f"{d}/split_rep{rep}.timev")[0] for rep in REPS)


def sharded(d):
    reps = []
    for rep in REPS:
        w = parse(f"{d}/total_rep{rep}.timev")[0]
        sh = [parse(f"{d}/shard{i}_rep{rep}.timev") for i in range(N)]
        reps.append((w, sum(x[1] for x in sh), sum(x[2] for x in sh)))
    return [st.mean(x[i] for x in reps) for i in range(3)]


def ref(bench, stem):
    if stem not in cfg["pbwt_shard"]["baselines"]:
        return [float("nan")] * 3
    reps = [parse(f"{bench}/{stem}_rep{rep}.timev") for rep in REPS]
    return [st.mean(x[i] for x in reps) for i in range(3)]


def num(x, spec="%.1f"):
    return "--" if x != x else spec % x


def ratio(a, *others):
    best = min(x for x in others if x == x)
    return "%.2f" % (a / best) if a == a and best > 0 else "--"


tools = [("pbwt_durbin", "PBWT (1 process)"), ("shard", fmt("PBWT (12 shards)")),
         ("mode0", "mode 0"), ("mode0_V", "scan-view"), ("mode3", "mode 3")]
out = []
for name, case in CASES.items():
    d = OUT + "/" + name
    vals = {t: (sharded(d) if t == "shard" else ref(case["bench_dir"], t)) for t, _ in tools}
    vals["split"] = [split_time(d), 0, 0]
    nq = format(case["n_queries"], ",").replace(",", "\\,")
    out.append((name, case["panel_label"], nq, vals))

with open(snakemake.output.csv, "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["case", "configuration", "wall_s", "cpu_s", "rss_GB"])
    for name, _, _, vals in out:
        for t, label in tools:
            v = vals[t]
            w.writerow([name, label, num(v[0]), num(v[1]), num(v[2], "%.2f")])
        if vals["split"][0] is not None:
            w.writerow([name, fmt("PBWT split of the queries into 12 shards"), "%.1f" % vals["split"][0], "", ""])

with open(snakemake.output.tex, "w") as f:
    f.write("\\begin{table}[!t]\n  \\centering\n")
    f.write(fmt("  \\caption{Wall time (s) of PBWT with the queries split in 12 shards run in parallel, against single-process PBWT and \\tool{} (12 threads), for the cases where \\tool{} is faster than single-process PBWT. ``Split'' is the time to cut the query set into the 12 shards (12 sequential \\texttt{pbwt -subsample} calls on the already converted query file); ``match + split'' is the total cost of the sharded PBWT. Mean of three runs; each shard process loads the whole panel. The last column is the wall time of \\tool{} \\textit{mode 3} divided by that of the faster PBWT configuration (single process or 12 shards, match + split).}\n  \\label{tab:pbwtshard}\n"))
    f.write(fmt("  \\begin{tabular}{llrrrrrrrr}\n    Panel & Queries & PBWT (1) & \\multicolumn{3}{c}{PBWT (12 shards)} & \\textit{mode 0} & scan-view & \\textit{mode 3} & \\textit{mode 3} / best PBWT \\\\\n"))
    f.write("    & & & match & split & match + split & & & & \\\\\n    \\midrule\n")
    for name, panel, nq, vals in out:
        r = [vals[t][0] for t, _ in tools]
        sp = vals["split"][0]
        tot = r[1] + (sp or 0)
        f.write("    %s & \\num{%s} & %s & %.1f & %s & %s & %s & %s & %s & %s \\\\\n" % (
            panel, nq.replace("\\,", ""), num(r[0]), r[1], "--" if sp is None else "%.1f" % sp, "--" if sp is None else "%.1f" % tot,
            num(r[2]), num(r[3]), num(r[4]), ratio(r[4], r[0], tot) if sp is not None else ratio(r[4], r[0], r[1]) + "$^{*}$"))
    f.write("  \\end{tabular}\n\\end{table}\n")
for name, _, _, vals in out:
    print(name, {t: tuple(round(x, 2) for x in vals[t]) for t, _ in tools})
