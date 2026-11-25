rule index_pbwt_durbin:
    input:
        exe = EXE["pbwt_durbin"],
        panel = lambda w: PANEL_OF_INDEX_DIR[w.d]
    output:
        pbwt = "{d}/durbin.pbwt",
        sites = "{d}/durbin.sites"
    wildcard_constraints:
        d = alternatives(PANEL_OF_INDEX_DIR)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbwt_durbin"]
    shell:
        """
        ( ulimit -v {CAP_KB}; {params.exe} -readVcfGT {input.panel} -write {output.pbwt} -writeSites {output.sites} > /dev/null 2>&1 )
        """


rule convert_query_pbwt_durbin:
    input:
        exe = EXE["pbwt_durbin"],
        query = lambda w: QUERY_OF_INDEX_DIR[w.q]
    output:
        pbwt = "{q}/durbin_query.pbwt",
        sites = "{q}/durbin_query.sites"
    wildcard_constraints:
        q = alternatives(QUERY_OF_INDEX_DIR)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbwt_durbin"]
    shell:
        """
        ( ulimit -v {CAP_KB}; {params.exe} -readVcfGT {input.query} -write {output.pbwt} -writeSites {output.sites} > /dev/null 2>&1 )
        """


rule baseline_pbwt_durbin:
    input:
        exe = EXE["pbwt_durbin"],
        panel = idx("durbin.pbwt"),
        query = lambda w: BENCH_CASE[w.b]["query_index_dir"] + "/durbin_query.pbwt"
    output:
        "{b}/pbwt_durbin_rep{rep}.timev"
    wildcard_constraints:
        b = alternatives(BENCH_CASE),
        rep = r"[0-9]+"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbwt_durbin"]
    shell:
        """
        bash {RUN} {CAP_KB} {output} "{input.panel} {input.query}" \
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
