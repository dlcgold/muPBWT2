rule index_mupbwt_cpp:
    input:
        exe = EXE["mupbwt_cpp"],
        panel = lambda w: config["panels"][w.panel]
    output:
        idx = INDEX + "/{panel}/mupbwt_cpp_t" + str(T) + ".ser",
        timev = expand(BENCH + "/{{panel}}/index_mupbwt_cpp_rep{r}.timev", r=REPS)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt_cpp"],
        prefix = BENCH + "/{panel}/index_mupbwt_cpp"
    shell:
        """
        bash {BUILD} {CAP_KB} {N_REPS} {params.prefix} "{output.idx}" \\
            "env OMP_NUM_THREADS={threads} {params.exe} -i {input.panel} -s {output.idx}@R"
        """


rule query_mupbwt_cpp:
    input:
        exe = EXE["mupbwt_cpp"],
        idx = lambda w: INDEX + "/" + config["cases"][w.case]["panel"] + "/mupbwt_cpp_t" + str(T) + ".ser",
        query = lambda w: config["queries"][config["cases"][w.case]["query"]]
    output:
        BENCH + "/{case}/mupbwt_cpp_rep{rep}.timev"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt_cpp"]
    shell:
        """
        bash {RUN} {CAP_KB} {output} {input.idx} \\
            "env OMP_NUM_THREADS={threads} {params.exe} -l {input.idx} -q {input.query} -o /dev/null"
        """


rule build_mupbwt_cpp:
    output:
        EXE["mupbwt_cpp"]
    conda: "../envs/build.yaml"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        repo = TOOLS["mupbwt_cpp"]["repo"],
        ref = TOOLS["mupbwt_cpp"]["ref"],
        src = TOOLS_SRC + "/muPBWT"
    shell:
        """
        exe=$(realpath -m {output})
        rm -rf {params.src}
        mkdir -p {params.src} $(dirname $exe)
        git clone -q {params.repo} {params.src}
        cd {params.src}
        git checkout -q {params.ref}
        export CXXFLAGS="${{CXXFLAGS:-}} -fpermissive"
        cmake -S . -B build -DCMAKE_BUILD_TYPE=Release > cmake.log 2>&1
        cmake --build build -j{threads} > make.log 2>&1
        cp build/mupbwt $exe
        """
