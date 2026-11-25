rule index_pbml:
    input:
        exe = EXE["pbml"],
        panel = lambda w: config["panels"][w.panel]
    output:
        idx = INDEX + "/{panel}/pbml_t" + str(T) + ".ser",
        timev = expand(BENCH + "/{{panel}}/index_pbml_rep{r}.timev", r=REPS)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbml"],
        prefix = BENCH + "/{panel}/index_pbml"
    shell:
        """
        bash {BUILD} {CAP_KB} {N_REPS} {params.prefix} "{output.idx}" \\
            "env OMP_NUM_THREADS=1 {params.exe} index -p {input.panel} -i {output.idx}@R -t 1"
        """


rule query_pbml:
    input:
        exe = EXE["pbml"],
        idx = lambda w: INDEX + "/" + config["cases"][w.case]["panel"] + "/pbml_t" + str(T) + ".ser",
        query = lambda w: config["queries"][config["cases"][w.case]["query"]]
    output:
        BENCH + "/{case}/pbml_rep{rep}.timev"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbml"],
        min_length = config["pbml_min_length"],
        min_occ = config["pbml_min_occ"]
    shell:
        """
        bash {RUN} {CAP_KB} {output} {input.idx} \\
            "env OMP_NUM_THREADS={threads} {params.exe} query -i {input.idx} -q {input.query} -o /dev/null -t {threads} -L {params.min_length} -k {params.min_occ}"
        """


rule build_pbml:
    output:
        EXE["pbml"]
    conda: "../envs/build.yaml"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        repo = TOOLS["pbml"]["repo"],
        ref = TOOLS["pbml"]["ref"],
        src = TOOLS_SRC + "/PBML"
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
        cp build/pbml $exe
        """
