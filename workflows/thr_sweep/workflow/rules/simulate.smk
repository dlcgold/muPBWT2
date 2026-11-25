rule simulate_pool:
    output:
        temp(POOLS_DIR + "/{pool}.trees")
    wildcard_constraints:
        pool = "query_scaling|scale_stress"
    conda: "../envs/stdpopsim.yaml"
    threads: 1
    resources:
        mem_gb = MEM_GB
    params:
        species = STDPOPSIM["species"],
        chromosome = STDPOPSIM["chromosome"],
        model = STDPOPSIM["demographic_model"],
        seed = STDPOPSIM["random_seed"],
        length_multiplier = STDPOPSIM["length_multiplier"],
        samples = lambda w: " ".join(
            str(POOLS[w.pool] if i == STDPOPSIM["sampled_population_index"] else 0)
            for i in range(STDPOPSIM["number_of_populations"]))
    shell:
        """
        ( ulimit -v {CAP_KB}; stdpopsim {params.species} -c {params.chromosome} -l {params.length_multiplier} \\
                      -s {params.seed} -d {params.model} -o {output} {params.samples} )
        """


rule pool_bcf:
    input:
        POOLS_DIR + "/{pool}.trees"
    output:
        temp(POOLS_DIR + "/{pool}.bcf")
    wildcard_constraints:
        pool = "query_scaling|scale_stress"
    conda: "../envs/stdpopsim.yaml"
    params:
        contig = STDPOPSIM["chromosome"].replace("chr", "")
    resources:
        mem_gb = MEM_GB
    shell:
        """
        ( ulimit -v {CAP_KB}; python {workflow.basedir}/scripts/trees_to_vcf.py {input} {params.contig} \\
                      | bcftools view -m2 -M2 -v snps -Ob -o {output} )
        """
