import csv
import os
import re

pattern = re.compile(r"(?P<combo>.+)_thr(?P<threshold>\d+)_rep(?P<rep>\d+)\.timev$")


def parse_elapsed(raw):
    seconds = 0.0
    for part in raw.split(":"):
        seconds = seconds * 60 + float(part)
    return seconds


rows = []
for path in snakemake.input:
    m = pattern.match(os.path.basename(path))
    wall_s = rss_kb = None
    for line in open(path):
        line = line.strip()
        if line.startswith("Elapsed (wall clock) time"):
            wall_s = parse_elapsed(line.split("): ", 1)[1])
        elif line.startswith("Maximum resident set size"):
            rss_kb = float(line.rsplit(":", 1)[1])
    if wall_s is None or rss_kb is None:
        continue
    rows.append({"combo": m["combo"], "threshold": int(m["threshold"]), "rep": int(m["rep"]),
                 "wall_s": wall_s, "max_rss_mb": rss_kb / 1024.0})

with open(snakemake.output[0], "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["combo", "threshold", "rep", "wall_s", "max_rss_mb"])
    w.writeheader()
    w.writerows(rows)
