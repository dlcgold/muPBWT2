rule sample_lists:
    input:
        RAW + "/chr{chromosome}.vcf.gz"
    output:
        panel = RAW + "/panel_samples_chr{chromosome}.txt",
        queries = RAW + "/query_samples_chr{chromosome}.txt"
    wildcard_constraints:
        chromosome = "|".join(CHROMOSOMES)
    conda: "../envs/bcftools.yaml"
    params:
        panel_end = int(KGP["panel_individuals"]),
        query_start = int(KGP["panel_individuals"]) + 1,
        query_end = int(KGP["panel_individuals"]) + int(KGP["query_individuals"])
    shell:
        """
        bcftools query -l {input} > {output.panel}.all
        sed -n "1,{params.panel_end}p" {output.panel}.all > {output.panel}
        sed -n "{params.query_start},{params.query_end}p" {output.panel}.all > {output.queries}
        rm {output.panel}.all
        """


rule make_panel:
    input:
        vcf = RAW + "/chr{chromosome}.vcf.gz",
        samples = RAW + "/panel_samples_chr{chromosome}.txt"
    output:
        INPUT + "/{chromosome}/panel_{chromosome}.bcf"
    wildcard_constraints:
        chromosome = "|".join(CHROMOSOMES)
    conda: "../envs/bcftools.yaml"
    resources:
        mem_gb = MEM_GB
    shell:
        """
        ( ulimit -v {CAP_KB}; bcftools view -m2 -M2 -v snps -S {input.samples} {input.vcf} -Ob -o {output} )
        """


rule make_queries:
    input:
        vcf = RAW + "/chr{chromosome}.vcf.gz",
        samples = RAW + "/query_samples_chr{chromosome}.txt"
    output:
        INPUT + "/{chromosome}/queries_{chromosome}_" + str(QUERY_HAPLOTYPES) + ".bcf"
    wildcard_constraints:
        chromosome = "|".join(CHROMOSOMES)
    conda: "../envs/bcftools.yaml"
    resources:
        mem_gb = MEM_GB
    shell:
        """
        ( ulimit -v {CAP_KB}; bcftools view -m2 -M2 -v snps -S {input.samples} {input.vcf} -Ob -o {output} )
        """
