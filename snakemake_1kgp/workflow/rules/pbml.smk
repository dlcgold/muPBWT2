rule runPbml:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbml", "{chr}", "{chr}.txt"),
    log:
        log = os.path.join(output_folder, "pbml", "{chr}", "full.log"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        OMP_NUM_THREADS=1 /usr/bin/time --verbose {pbml} {input.panel} {input.query} 1 {output.out} 2> {log.log}
        """
rule extractPbml:
    input:
        os.path.join(output_folder, "pbml", "{chr}", "full.log"),
    output:
        bcsv = os.path.join(output_folder, "pbml", "{chr}", "make.time.csv"),
        qcsv = os.path.join(output_folder, "pbml", "{chr}", "exe.time.csv"), 
    shell:
        """
        python workflow/scripts/parse_pbml.py 4908 0 {wildcards.chr} {n_queries} pbml {output.bcsv} {output.qcsv} < {input}
        """


rule runPbmlM:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbml_{t}", "{chr}", "{chr}.txt"),
    log:
        log = os.path.join(output_folder, "pbml_{t}", "{chr}", "full.log"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        OMP_NUM_THREADS={t} /usr/bin/time --verbose {pbml} {input.panel} {input.query} 1 {output.out} 2> {log.log}
        """

rule extractPbmlT:
    input:
        os.path.join(output_folder, "pbml_{t}", "{chr}", "full.log"),
    output:
        bcsv = os.path.join(output_folder, "pbml_{t}", "{chr}", "make.time.csv"),
        qcsv = os.path.join(output_folder, "pbml_{t}", "{chr}", "exe.time.csv"), 
    shell:
        """
        python workflow/scripts/parse_pbml.py 4908 0 {wildcards.chr} {n_queries} pbml_{wildcards.t} {output.bcsv} {output.qcsv} < {input}
        """
