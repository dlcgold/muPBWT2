P = config["pbwt_shard"]
P_N = int(P["shards"])
P_OUT = OUT + "/pbwt_shard"
P_WORK = OUT + "/pbwt_shard_work"
PBWT = EXE["pbwt_durbin"]
STEMS = P["baselines"]


rule shard_split:
    input:
        exe = PBWT,
        query = lambda w: CASES[w.case]["query_index_dir"] + "/durbin_query.pbwt"
    output:
        shards = expand(P_WORK + "/{{case}}/shard{i}.pbwt", i=range(P_N)),
        split = expand(P_OUT + "/{{case}}/split_rep{r}.timev", r=REPS)
    wildcard_constraints:
        case = "|".join(CASES)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        total = lambda w: CASES[w.case]["total_haplotypes"],
        workdir = P_WORK + "/{case}",
        outdir = P_OUT + "/{case}",
        reps = " ".join(str(r) for r in REPS)
    shell:
        """
        mkdir -p {params.workdir} {params.outdir}
        for r in {params.reps}; do
            /usr/bin/time -v -o {params.outdir}/split_rep$r.timev \
                bash {workflow.basedir}/scripts/make_shards.sh {PBWT} {input.query} {params.workdir} {params.total} {P_N}
        done
        """


rule shard_run:
    input:
        exe = PBWT,
        shards = expand(P_WORK + "/{{case}}/shard{i}.pbwt", i=range(P_N)),
        panel = lambda w: CASES[w.case]["index_dir"] + "/durbin.pbwt"
    output:
        P_OUT + "/{case}/total_rep{rep}.timev"
    wildcard_constraints:
        case = "|".join(CASES),
        rep = r"[0-9]+"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        workdir = P_WORK + "/{case}",
        outdir = P_OUT + "/{case}"
    shell:
        """
        cat {input.panel} {input.shards} > /dev/null
        /usr/bin/time -v -o {output} \
            bash {workflow.basedir}/scripts/run_shards.sh {PBWT} {input.panel} {params.workdir} {params.outdir} {wildcards.rep} {P_N} {CAP_KB}
        """


rule shard_table:
    input:
        sharded = expand(P_OUT + "/{case}/total_rep{rep}.timev", case=CASES, rep=REPS),
        split = expand(P_OUT + "/{case}/split_rep{rep}.timev", case=CASES, rep=REPS),
        baseline = [c["bench_dir"] + "/" + stem + "_rep" + str(r) + ".timev"
                    for c in CASES.values() for stem in STEMS for r in REPS]
    output:
        tex = TABLES + "/pbwt_shard.tex",
        csv = TABLES + "/pbwt_shard.csv"
    conda: "../envs/python.yaml"
    script: "../scripts/make_shard_table.py"
