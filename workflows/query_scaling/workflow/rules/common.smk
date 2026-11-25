import re

OUT = config["out_dir"]
T = int(config["threads"])
REPS = list(range(1, int(config["reps"]) + 1))
N_REPS = len(REPS)
INDEX = OUT + "/resources/indexes"
BENCH = OUT + "/resources/benchmarks"
RESULTS = OUT + "/results"

PANELS = list(config["panels"])
QUERIES = list(config["queries"])
CASES = list(config["cases"])
VARIANTS = list(config["variants"])
RUN = workflow.basedir + "/scripts/run_capped.sh"
BUILD = workflow.basedir + "/scripts/run_index.sh"

wildcard_constraints:
    panel = "|".join(PANELS),
    qid = "|".join(QUERIES),
    case = "|".join(CASES),
    variant = "|".join(VARIANTS),
    rep = r"[0-9]+"


def alternatives(values):
    return "|".join(re.escape(v) for v in values) or "NO_MATCH_ANYWHERE"


DATA = config["data"]
STDPOPSIM = DATA["stdpopsim"]
QS = DATA["query_scaling"]
POOL_HAPLOTYPES = QS["panel_haplotypes"] + max(QS["query_sizes"])
SUBSETS = {config["panels"]["150k"]: (0, QS["panel_haplotypes"])}
for size in QS["query_sizes"]:
    SUBSETS[config["queries"][f"n{size}"]] = (QS["panel_haplotypes"], size)


for path, (first, count) in SUBSETS.items():
    if first % 2 or count % 2:
        raise WorkflowError(f"{path}: haplotype counts must be even")
    if first + count > POOL_HAPLOTYPES:
        raise WorkflowError(f"{path}: needs {first + count} haplotypes but the pool has {POOL_HAPLOTYPES}")
