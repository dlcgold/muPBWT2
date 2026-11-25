R_OUT = OUT + "/rss_cap"


def index_of(w):
    index = R["cases"][w.case].get("index")
    if index is None:
        return []
    suffix = {"mupbwt_cpp": "/mupbwt_cpp_t", "pbml": "/pbml_t"}[index]
    return R["index_dir"] + suffix + str(T) + ".ser"


def query_of(w):
    key = R["cases"][w.case].get("query")
    return R["queries"][key] if key else []


def panel_of(w):
    return R["panel"] if "{panel}" in R["cases"][w.case]["args"] else []


rule rss_cap_case:
    input:
        exe = lambda w: EXE[R["cases"][w.case]["tool"]],
        index = index_of,
        query = query_of,
        panel = panel_of
    output:
        R_OUT + "/{case}.timev"
    wildcard_constraints:
        case = "|".join(R["cases"])
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        tool = lambda w: EXE[R["cases"][w.case]["tool"]],
        omp = lambda w: R["cases"][w.case]["omp"],
        cap = R["cap_gb"],
        args = lambda w: R["cases"][w.case]["args"].format(
            index=index_of(w), panel=R["panel"],
            query=R["queries"].get(R["cases"][w.case].get("query"), ""),
            scratch=R_OUT + "/pbml_index_scratch.ser")
    shell:
        """
        OMP_NUM_THREADS={params.omp} python3 -I {workflow.basedir}/scripts/rss_cap_run.py {params.cap} {output} {params.tool} {params.args}
        rm -f {R_OUT}/pbml_index_scratch.ser
        """
