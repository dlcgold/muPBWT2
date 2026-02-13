rule runPbml:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbml", "{chr}", "{chr}.txt"),
        bcsv = os.path.join(output_folder, "pbml", "{chr}", "make.csv"),
        qcsv = os.path.join(output_folder, "pbml", "{chr}", "exe.csv"), 
    log:
        log = os.path.join(output_folder, "pbml", "{chr}", "full.log"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        OMP_NUM_THREADS=1 /usr/bin/time --verbose {pbml} {input.panel} {input.query} 1 {output.out} 2> {log.log}
        python worflow/scripts/parse_pbml.py 4908 0 {wildcards.chr} {n_queries} (output.bcsv) {output.qcsv} < {log.log}
        """

rule runPbmlM:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbml_{t}", "{chr}", "{chr}.txt"),
        bcsv = os.path.join(output_folder, "pbml_{t}", "{chr}", "make.csv"),
        qcsv = os.path.join(output_folder, "pbml_{t}", "{chr}", "exe.csv"), 
    log:
        log = os.path.join(output_folder, "pbml_{t}", "{chr}", "full.log"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /OMP_NUM_THREADS={t} usr/bin/time --verbose {pbml} {input.panel} {input.query} 1 {output.out} 2> {log.log}
        python worflow/scripts/parse_bml.py 4908 0 {wildcards.chr} {n_queries} (output.bcsv) {output.qcsv} < {log.log}
        "
