rule sample_lists:
    input:
        RAW + "/chr{chromosome}.vcf.gz"
    output:
        panel = temp(RAW + "/panel_samples_chr{chromosome}.txt"),
        queries = temp(RAW + "/query_samples_chr{chromosome}.txt")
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
        vcf = lambda w: RAW + "/chr" + CHROMOSOME_OF_PANEL[w.path] + ".vcf.gz",
        samples = lambda w: RAW + "/panel_samples_chr" + CHROMOSOME_OF_PANEL[w.path] + ".txt"
    output:
        "{path}"
    wildcard_constraints:
        path = alternatives(CHROMOSOME_OF_PANEL)
    conda: "../envs/bcftools.yaml"
    resources:
        mem_gb = MEM_GB
    shell:
        """
        ( ulimit -v {CAP_KB}; bcftools view -m2 -M2 -v snps -S {input.samples} {input.vcf} -Ob -o {output} )
        """


rule make_queries:
    input:
        vcf = lambda w: RAW + "/chr" + CHROMOSOME_OF_QUERY[w.path] + ".vcf.gz",
        samples = lambda w: RAW + "/query_samples_chr" + CHROMOSOME_OF_QUERY[w.path] + ".txt"
    output:
        "{path}"
    wildcard_constraints:
        path = alternatives(CHROMOSOME_OF_QUERY)
    conda: "../envs/bcftools.yaml"
    resources:
        mem_gb = MEM_GB
    shell:
        """
        ( ulimit -v {CAP_KB}; bcftools view -m2 -M2 -v snps -S {input.samples} {input.vcf} -Ob -o {output} )
        """
