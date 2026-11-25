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
SS = DATA["scale_stress"]
POOL_HAPLOTYPES = SS["query_haplotypes"] + max(SS["panel_sizes"])
SUBSETS = {config["queries"]["queries"]: (0, SS["query_haplotypes"])}
for count in SS["panel_sizes"]:
    tier = f"{round(count, -4) // 1000 if count >= 10000 else count // 1000}k"
    SUBSETS[config["panels"][tier]] = (SS["query_haplotypes"], count)


for path, (first, count) in SUBSETS.items():
    if first % 2 or count % 2:
        raise WorkflowError(f"{path}: haplotype counts must be even")
    if first + count > POOL_HAPLOTYPES:
        raise WorkflowError(f"{path}: needs {first + count} haplotypes but the pool has {POOL_HAPLOTYPES}")
