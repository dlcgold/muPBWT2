rule download_vcf:
    output:
        temp(RAW + "/chr{chromosome}.vcf.gz")
    wildcard_constraints:
        chromosome = "|".join(CHROMOSOMES) or "NO_MATCH_ANYWHERE"
    conda: "../envs/bcftools.yaml"
    params:
        url = lambda w: KGP["url_template"].format(chromosome=w.chromosome)
    shell:
        """
        curl -L --fail -s -C - --retry 30 --retry-delay 10 --retry-all-errors --speed-limit 100000 --speed-time 60 -o {output} {params.url}
        """
