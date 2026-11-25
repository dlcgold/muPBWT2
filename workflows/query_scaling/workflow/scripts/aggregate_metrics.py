import csv
import os

config = snakemake.config
reps = list(range(1, int(config["reps"]) + 1))
threads = int(config["threads"])
bench_dir = config["out_dir"] + "/resources/benchmarks"
index_dir = config["out_dir"] + "/resources/indexes"
cases = {cid: {"panel": c["panel"], "group_cols": c["group"]} for cid, c in config["cases"].items()}
index_entries = [(s, p) for p in config["panels"] for s in ["index_mupbwtc", "index_mupbwt_cpp", "index_pbml", "index_pbwt_durbin"]]
index_entries += [("index_pbwt_durbin_query", q) for q in config["queries"]]

INDEX_FILE = {"mupbwt_cpp": f"mupbwt_cpp_t{threads}.ser", "pbml": f"pbml_t{threads}.ser",
              "pbwt_durbin": "durbin.pbwt"}
STEP_FILE = {"index_mupbwtc": f"mupbwtc_t{threads}.ser", "index_mupbwt_cpp": f"mupbwt_cpp_t{threads}.ser",
             "index_pbml": f"pbml_t{threads}.ser", "index_pbwt_durbin": "durbin.pbwt",
             "index_pbwt_durbin_query": "durbin_query.pbwt"}


def built_elsewhere(item_id, fname):
    import os
    return os.path.exists(f"{index_dir}/{item_id}/{fname}.SOURCE")

TOOL_STEM = {
    "mupbwtc_new_phi": "mode0",
    "mupbwtc_new_phi_U": "mode0_U",
    "mupbwtc_new_phi_V": "mode0_V",
    "mupbwtc_new_phi_V_U": "mode0_V_U",
    "mupbwtc_opt_light": "mode1",
    "mupbwtc_opt_q": "mode2",
    "mupbwtc_opt_batch": "mode3",
    "mupbwt_cpp": "mupbwt_cpp",
    "pbml": "pbml",
    "pbwt_durbin": "pbwt_durbin",
}
SINGLE_THREADED = {"pbwt_durbin"}


def parse_timev(path):
    try:
        with open(path) as f:
            text = f.read()
    except FileNotFoundError:
        return None
    status = "ok"
    elapsed = rss_kb = user_s = sys_s = None
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("Command terminated by signal"):
            status = "signal " + line.rsplit(" ", 1)[1]
        elif line.startswith("Exit status:"):
            code = line.rsplit(":", 1)[1].strip()
            if code != "0" and status == "ok":
                status = code if code in ("index_failed", "built_elsewhere") else f"exit {code}"
        elif line.startswith("Elapsed (wall clock) time"):
            raw = line.split("): ", 1)[1].strip()
            elapsed = _parse_elapsed(raw)
        elif line.startswith("Maximum resident set size"):
            rss_kb = float(line.rsplit(":", 1)[1].strip())
        elif line.startswith("User time (seconds)"):
            user_s = float(line.rsplit(":", 1)[1].strip())
        elif line.startswith("System time (seconds)"):
            sys_s = float(line.rsplit(":", 1)[1].strip())
    if status == "ok" and (elapsed is None or rss_kb is None):
        status = "unparsable"
    cpu_s = None if user_s is None else user_s + (sys_s or 0)
    return {"Status": status, "time_s": elapsed,
            "max_rss_mb": None if rss_kb is None else rss_kb / 1024.0, "cpu_time_s": cpu_s}


def _parse_elapsed(raw):
    parts = raw.split(":")
    parts = [float(p) for p in parts]
    if len(parts) == 3:
        h, m, s = parts
    elif len(parts) == 2:
        h, (m, s) = 0, parts
    else:
        return parts[0]
    return h * 3600 + m * 60 + s


rows = []
for case_id, case in cases.items():
    group_cols = case["group_cols"]
    for rep in reps:
        for tool, stem in TOOL_STEM.items():
            path = f"{bench_dir}/{case_id}/{stem}_rep{rep}.timev"
            m = parse_timev(path)
            if m is None:
                continue
            idx_file = INDEX_FILE.get(tool, f"mupbwtc_t{threads}.ser")
            row = {"Tool": tool, **group_cols, "Rep": rep,
                   "Threads": 1 if tool in SINGLE_THREADED else threads, **m,
                   "IndexBuiltElsewhere": built_elsewhere(case["panel"], idx_file)}
            rows.append(row)

fieldnames = ["Tool"] + list(next(iter(cases.values()))["group_cols"].keys()) + \
    ["Rep", "Threads", "Status", "time_s", "max_rss_mb", "cpu_time_s", "IndexBuiltElsewhere"]
with open(snakemake.output.csv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fieldnames)
    w.writeheader()
    for r in rows:
        w.writerow(r)
print(f"wrote {len(rows)} rows to {snakemake.output.csv}")

INDEX_SINGLE_THREADED = {"index_pbwt_durbin", "index_pbwt_durbin_query"}
index_rows = []
for stem, item_id in index_entries:
    for rep in reps:
        m = parse_timev(f"{bench_dir}/{item_id}/{stem}_rep{rep}.timev")
        if m is None:
            continue
        index_rows.append({"Step": stem, "Id": item_id, "Rep": rep,
                           "Threads": 1 if stem in INDEX_SINGLE_THREADED else threads, **m,
                           "IndexBuiltElsewhere": built_elsewhere(item_id, STEP_FILE[stem])})

index_fieldnames = ["Step", "Id", "Rep", "Threads", "Status", "time_s", "max_rss_mb", "cpu_time_s",
                    "IndexBuiltElsewhere"]
with open(snakemake.output.index_csv, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=index_fieldnames)
    w.writeheader()
    for r in index_rows:
        w.writerow(r)
print(f"wrote {len(index_rows)} rows to {snakemake.output.index_csv}")
