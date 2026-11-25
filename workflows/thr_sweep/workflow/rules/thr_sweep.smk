S = config["thr_sweep"]
S_OUT = OUT + "/thr_sweep"


rule sweep_query:
    input:
        exe = EXE["mupbwtc"],
        idx = lambda w: CASES[w.case]["index_dir"] + "/mupbwtc_t" + str(T) + ".ser",
        query = lambda w: CASES[w.case]["query"]
    output:
        S_OUT + "/benchmarks/{case}_thr{threshold}_rep{rep}.timev"
    wildcard_constraints:
        case = "|".join(CASES),
        threshold = r"[0-9]+",
        rep = r"[0-9]+"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwtc"]
    shell:
        """
        cat {input.idx} {input.query} > /dev/null
        /usr/bin/time -v -o {output} {params.exe} query -i {input.idx} -q {input.query} -t {threads} -m 0 --thr={wildcards.threshold} > /dev/null 2> /dev/null
        """


rule sweep_aggregate:
    input:
        expand(S_OUT + "/benchmarks/{case}_thr{threshold}_rep{rep}.timev", case=CASES, threshold=S["thresholds"], rep=REPS)
    output:
        S_OUT + "/sweep_results.csv"
    conda: "../envs/python.yaml"
    script: "../scripts/aggregate_sweep.py"


rule sweep_analyze:
    input:
        S_OUT + "/sweep_results.csv"
    output:
        S_OUT + "/sweep_analysis.md"
    conda: "../envs/pandas.yaml"
    params:
        combos = CASES,
        chosen = S["chosen_threshold"]
    script: "../scripts/analyze_sweep.py"


rule sweep_plot:
    input:
        S_OUT + "/sweep_results.csv"
    output:
        raw = S_OUT + "/sweep_raw_times.png",
        regret = S_OUT + "/sweep_regret.png"
    conda: "../envs/plots.yaml"
    params:
        combos = CASES,
        chosen = S["chosen_threshold"]
    script: "../scripts/plot_sweep.py"
