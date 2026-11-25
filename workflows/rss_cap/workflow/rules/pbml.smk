rule index_pbml:
    input:
        exe = EXE["pbml"],
        panel = lambda w: PANEL_OF_INDEX_DIR[w.d]
    output:
        "{d}/pbml_t" + str(T) + ".ser"
    wildcard_constraints:
        d = alternatives(PANEL_OF_INDEX_DIR)
    threads: T
    resources:
        mem_gb = MEM_GB
    params:
        exe = EXE["pbml"]
    shell:
        """
        ( ulimit -v {CAP_KB}; env OMP_NUM_THREADS=1 {params.exe} index -p {input.panel} -i {output} -t 1 )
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
