A = config["ablation"]
A_OUT = OUT + "/ablation"
BASELINES = ["mode0", "mode0_V", "mupbwt_cpp"]


rule ablation_query:
    input:
        exe = EXE["mupbwtc"],
        idx = lambda w: CASES[w.case]["index_dir"] + "/mupbwtc_t" + str(T) + ".ser",
        query = lambda w: CASES[w.case]["query"]
    output:
        A_OUT + "/{case}_{x}_rep{rep}.timev"
    wildcard_constraints:
        case = "|".join(CASES),
        x = "|".join(A["thresholds"]),
        rep = r"[0-9]+"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwtc"],
        thr = lambda w: A["thresholds"][w.x]
    shell:
        """
        bash {RUN} {CAP_KB} {output} {input.idx} \
            "{params.exe} query -i {input.idx} -q {input.query} -t {threads} -m 0 --thr={params.thr} > /dev/null"
        """


rule ablation_table:
    input:
        own = expand(A_OUT + "/{case}_{x}_rep{rep}.timev", case=CASES, x=A["thresholds"], rep=REPS),
        baseline = [c["bench_dir"] + "/" + stem + "_rep" + str(r) + ".timev"
                    for c in CASES.values() for stem in BASELINES for r in REPS]
    output:
        tex = TABLES + "/ablation.tex",
        csv = TABLES + "/ablation.csv"
    conda: "../envs/python.yaml"
    params:
        out_dir = A_OUT
    script: "../scripts/make_ablation_table.py"
