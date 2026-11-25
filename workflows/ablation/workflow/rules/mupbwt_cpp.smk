rule index_mupbwt_cpp:
    input:
        exe = EXE["mupbwt_cpp"],
        panel = lambda w: PANEL_OF_INDEX_DIR[w.d]
    output:
        "{d}/mupbwt_cpp_t" + str(T) + ".ser"
    wildcard_constraints:
        d = alternatives(PANEL_OF_INDEX_DIR)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt_cpp"]
    shell:
        """
        ( ulimit -v {CAP_KB}; env OMP_NUM_THREADS={threads} {params.exe} -i {input.panel} -s {output} )
        """


rule baseline_mupbwt_cpp:
    input:
        exe = EXE["mupbwt_cpp"],
        idx = idx("mupbwt_cpp_t" + str(T) + ".ser"),
        query = query
    output:
        "{b}/mupbwt_cpp_rep{rep}.timev"
    wildcard_constraints:
        b = alternatives(BENCH_CASE),
        rep = r"[0-9]+"
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["mupbwt_cpp"]
    shell:
        """
        bash {RUN} {CAP_KB} {output} {input.idx} \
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
