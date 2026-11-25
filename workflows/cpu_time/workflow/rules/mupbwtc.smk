rule index_mupbwtc:
    input:
        exe = EXE["mupbwt2"],
        panel = lambda w: PANEL_OF_INDEX_DIR[w.d]
    output:
        "{d}/mupbwtc_t" + str(T) + ".ser"
    wildcard_constraints:
        d = alternatives(PANEL_OF_INDEX_DIR)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt2"]
    shell:
        """
        ( ulimit -v {CAP_KB}; {params.exe} index -i {input.panel} -o {output} -t {threads} )
        """


rule baseline_mupbwtc:
    input:
        exe = EXE["mupbwt2"],
        idx = idx("mupbwtc_t" + str(T) + ".ser"),
        query = query
    output:
        "{b}/{stem}_rep{rep}.timev"
    wildcard_constraints:
        b = alternatives(BENCH_CASE),
        stem = "mode0|mode0_V|mode3",
        rep = r"[0-9]+"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt2"],
        flags = lambda w: {"mode0": "-m 0", "mode0_V": "-m 0 -V", "mode3": "-m 3"}[w.stem]
    shell:
        """
        bash {RUN} {CAP_KB} {output} {input.idx} \
            "{params.exe} query -i {input.idx} -q {input.query} -t {threads} {params.flags} > /dev/null"
        """


rule build_mupbwtc:
    output:
        EXE["mupbwt2"]
    conda: "../envs/build.yaml"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        repo = TOOLS["mupbwt2"]["repo"],
        ref = TOOLS["mupbwt2"]["ref"],
        src = TOOLS_SRC + "/mupbwt2"
    shell:
        """
        exe=$(realpath -m {output})
        rm -rf {params.src}
        mkdir -p {params.src} $(dirname $exe)
        git clone -q {params.repo} {params.src}
        cd {params.src}
        git checkout -q {params.ref}
        git clone -q --recursive https://github.com/samtools/htslib.git htslib
        git clone -q https://github.com/attractivechaos/klib.git klib
        (cd htslib && autoreconf -i > /dev/null 2>&1 && ./configure --disable-libcurl > /dev/null && make -j{threads} > /dev/null 2>&1)
        export LDFLAGS="${{LDFLAGS:-}} -Wl,-rpath,$PWD/htslib"
        make -j{threads} > make.log 2>&1
        cp bin/mupbwt2 $exe
        """
