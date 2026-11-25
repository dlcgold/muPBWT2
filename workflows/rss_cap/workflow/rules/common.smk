import re


def alternatives(values):
    return "|".join(re.escape(v) for v in values) or "NO_MATCH_ANYWHERE"


PANEL_OF_INDEX_DIR = {c["index_dir"]: c["panel"] for c in CASES.values() if "index_dir" in c}
QUERY_OF_INDEX_DIR = {c["query_index_dir"]: c["query"] for c in CASES.values() if "query_index_dir" in c}
BENCH_CASE = {c["bench_dir"]: c for c in CASES.values() if "bench_dir" in c}


def idx(name):
    return lambda w: BENCH_CASE[w.b]["index_dir"] + "/" + name


def query(w):
    return BENCH_CASE[w.b]["query"]


DATA = config["data"]
STDPOPSIM = DATA["stdpopsim"]
QS = DATA["query_scaling"]
SS = DATA["scale_stress"]
POOLS = {
    "query_scaling": QS["panel_haplotypes"] + max(QS["query_sizes"]),
    "scale_stress": SS["query_haplotypes"] + max(SS["panel_sizes"])
}

RECIPES = {}
RECIPES[config["rss_cap"]["panel"]] = config["rss_cap"]["panel_data"]
for key, path in config["rss_cap"]["queries"].items():
    RECIPES[path] = config["rss_cap"]["queries_data"][key]
KGP_PANEL = {}
KGP_QUERY = {}
SUBSETS = {}
for path, r in RECIPES.items():
    if r["source"] == "1kgp":
        (KGP_PANEL if r["part"] == "panel" else KGP_QUERY)[path] = str(r["chromosome"])
    elif r["source"] == "query_scaling":
        SUBSETS[path] = ("query_scaling", 0, QS["panel_haplotypes"]) if r["part"] == "panel" else ("query_scaling", QS["panel_haplotypes"], r["haplotypes"])
    else:
        SUBSETS[path] = ("scale_stress", SS["query_haplotypes"], r["haplotypes"]) if r["part"] == "panel" else ("scale_stress", 0, SS["query_haplotypes"])

for path, (pool, first, count) in SUBSETS.items():
    if first % 2 or count % 2:
        raise WorkflowError(f"{path}: haplotype counts must be even")
    if first + count > POOLS[pool]:
        raise WorkflowError(f"{path}: needs {first + count} haplotypes but the pool {pool} has {POOLS[pool]}")

KGP = DATA.get("1kgp", {})
CHROMOSOMES = sorted(set(KGP_PANEL.values()) | set(KGP_QUERY.values()))
