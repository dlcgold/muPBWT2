M_OUT = OUT + "/memory_stats"


rule stats_case:
    input:
        exe = EXE["mupbwtc"],
        idx = lambda w: CASES[w.case]["index_dir"] + "/mupbwtc_t" + str(T) + ".ser"
    output:
        M_OUT + "/{case}.txt"
    wildcard_constraints:
        case = "|".join(CASES)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwtc"],
        err = M_OUT + "/{case}.err"
    shell:
        """
        {params.exe} stats -i {input.idx} -t 1 > {output} 2> {params.err}
        echo disk_bytes,$(stat -c %s {input.idx}) >> {output}
        """


rule memory_tables:
    input:
        expand(M_OUT + "/{case}.txt", case=CASES)
    output:
        components = TABLES + "/memory_components.tex",
        rho = TABLES + "/rho_stats.tex"
    conda: "../envs/python.yaml"
    script: "../scripts/make_memory_tables.py"
