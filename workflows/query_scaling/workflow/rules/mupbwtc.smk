rule index_mupbwtc:
    input:
        exe = EXE["mupbwt2"],
        panel = lambda w: config["panels"][w.panel]
    output:
        idx = INDEX + "/{panel}/mupbwtc_t" + str(T) + ".ser",
        timev = expand(BENCH + "/{{panel}}/index_mupbwtc_rep{r}.timev", r=REPS)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt2"],
        prefix = BENCH + "/{panel}/index_mupbwtc"
    shell:
        """
        bash {BUILD} {CAP_KB} {N_REPS} {params.prefix} "{output.idx}" \\
            "{params.exe} index -i {input.panel} -o {output.idx}@R -t {threads}"
        """


rule query_mupbwtc:
    input:
        exe = EXE["mupbwt2"],
        idx = lambda w: INDEX + "/" + config["cases"][w.case]["panel"] + "/mupbwtc_t" + str(T) + ".ser",
        query = lambda w: config["queries"][config["cases"][w.case]["query"]]
    output:
        BENCH + "/{case}/{variant}_rep{rep}.timev"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt2"],
        flags = lambda w: config["variants"][w.variant]
    shell:
        """
        bash {RUN} {CAP_KB} {output} {input.idx} \\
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
