rule subset_haplotypes:
    input:
        POOLS_DIR + "/query_scaling.bcf"
    output:
        "{path}"
    wildcard_constraints:
        path = alternatives(SUBSETS)
    conda: "../envs/bcftools.yaml"
    params:
        first_individual = lambda w: SUBSETS[w.path][0] // 2,
        last_individual = lambda w: (SUBSETS[w.path][0] + SUBSETS[w.path][1]) // 2 - 1
    resources:
        mem_gb = MEM_GB
    shell:
        """
        ( ulimit -v {CAP_KB}; bcftools view -S <(seq -f "tsk_%g" {params.first_individual} {params.last_individual}) {input} -Ob -o {output} )
        """
