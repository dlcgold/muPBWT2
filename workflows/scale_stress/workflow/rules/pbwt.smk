rule index_pbwt_durbin:
    input:
        exe = EXE["pbwt_durbin"],
        panel = lambda w: config["panels"][w.panel]
    output:
        pbwt = INDEX + "/{panel}/durbin.pbwt",
        sites = INDEX + "/{panel}/durbin.sites",
        timev = expand(BENCH + "/{{panel}}/index_pbwt_durbin_rep{r}.timev", r=REPS)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbwt_durbin"],
        prefix = BENCH + "/{panel}/index_pbwt_durbin"
    shell:
        """
        bash {BUILD} {CAP_KB} {N_REPS} {params.prefix} "{output.pbwt} {output.sites}" \\
            "{params.exe} -readVcfGT {input.panel} -write {output.pbwt}@R -writeSites {output.sites}@R > /dev/null 2>&1"
        """


rule convert_query_pbwt_durbin:
    input:
        exe = EXE["pbwt_durbin"],
        query = lambda w: config["queries"][w.qid]
    output:
        pbwt = INDEX + "/{qid}/durbin_query.pbwt",
        sites = INDEX + "/{qid}/durbin_query.sites",
        timev = expand(BENCH + "/{{qid}}/index_pbwt_durbin_query_rep{r}.timev", r=REPS)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbwt_durbin"],
        prefix = BENCH + "/{qid}/index_pbwt_durbin_query"
    shell:
        """
        bash {BUILD} {CAP_KB} {N_REPS} {params.prefix} "{output.pbwt} {output.sites}" \\
            "{params.exe} -readVcfGT {input.query} -write {output.pbwt}@R -writeSites {output.sites}@R > /dev/null 2>&1"
        """


rule query_pbwt_durbin:
    input:
        exe = EXE["pbwt_durbin"],
        panel = lambda w: INDEX + "/" + config["cases"][w.case]["panel"] + "/durbin.pbwt",
        query = lambda w: INDEX + "/" + config["cases"][w.case]["query"] + "/durbin_query.pbwt"
    output:
        BENCH + "/{case}/pbwt_durbin_rep{rep}.timev"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbwt_durbin"]
    shell:
        """
        bash {RUN} {CAP_KB} {output} "{input.panel} {input.query}" \\
            "{params.exe} -read {input.panel} -matchDynamic {input.query} > /dev/null"
        """


rule build_pbwt_durbin:
    output:
        EXE["pbwt_durbin"]
    conda: "../envs/build.yaml"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        repo = TOOLS["pbwt_durbin"]["repo"],
        ref = TOOLS["pbwt_durbin"]["ref"],
        src = TOOLS_SRC + "/pbwt"
    shell:
        """
        exe=$(realpath -m {output})
        rm -rf {params.src}
        mkdir -p {params.src} $(dirname $exe)
        git clone -q --recursive https://github.com/samtools/htslib.git {params.src}/htslib
        git clone -q {params.repo} {params.src}/pbwt
        (cd {params.src}/htslib && autoreconf -i > /dev/null 2>&1 && ./configure --disable-libcurl --disable-s3 --disable-gcs --without-libdeflate > /dev/null 2>&1 && make -j{threads} > /dev/null 2>&1)
        cd {params.src}/pbwt
        git checkout -q {params.ref}
        make -j{threads} > make.log 2>&1
        cp pbwt $exe
        """
