import re

DATA = config["data"]
KGP = DATA["1kgp"]
CHROMOSOMES = [str(c) for c in KGP["chromosomes"]]
QUERY_HAPLOTYPES = 2 * int(KGP["query_individuals"])
config["panels"] = {"chr" + c: config["panel_path"].format(chromosome=c) for c in CHROMOSOMES}
config["queries"] = {"chr" + c: config["query_path"].format(chromosome=c, query_haplotypes=QUERY_HAPLOTYPES) for c in CHROMOSOMES}
config["cases"] = {"chr" + c: {"panel": "chr" + c, "query": "chr" + c, "group": {"Chromosome": c, "QuerySize": QUERY_HAPLOTYPES}} for c in CHROMOSOMES}
config["plot"]["x_order"] = CHROMOSOMES
config["plot"]["x_labels"] = CHROMOSOMES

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


CHROMOSOME_OF_PANEL = {config["panels"][k]: k.replace("chr", "") for k in config["panels"]}
CHROMOSOME_OF_QUERY = {config["queries"][k]: k.replace("chr", "") for k in config["queries"]}
