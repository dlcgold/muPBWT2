rule extractVerbose:
    input:
        time = os.path.join(output_folder, "{tool}", "{chr}", "{file}.time")
    output:
        os.path.join(output_folder, "{tool}", "{chr}", "{file}.time.csv")
    shell:
        """
        python workflow/scripts/time_verbose_extractor.py \
        {wildcards.tool} 4908 0 {wildcards.chr} {n_queries} < {input.time} > {output}
        """
rule mergeExeTime:
    input:
        expand(
            os.path.join(output_folder, "mupbwt", "{chr}", "exe.time.csv"),
            chr = PANELS, 
            t = t,
        ),
        expand(
            os.path.join(output_folder, "mupbwtc", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "mupbwt_{t}", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "mupbwtc_{t}", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "pbml", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "pbml_{t}", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "pbmlRecon", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "pbmlRecon_{t}", "{chr}", "exe.time.csv"),
            chr = PANELS,
            t = t,
        )


    output:
        os.path.join(results_folder, "data", "exe-time.csv"),
    conda: "../envs/csvkit.yml"
    shell:
        """
        csvstack {input} > {output}
        """

rule mergeMakeTime:
    input:
        expand(
            os.path.join(output_folder, "mupbwt", "{chr}", "make.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "mupbwtc", "{chr}", "make.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "pbml", "{chr}", "make.time.csv"),
            chr = PANELS,
            t = t,
        ),
        expand(
            os.path.join(output_folder, "pbmlRecon", "{chr}", "make.time.csv"),
            chr = PANELS,
            t = t,
        ),

    output:
        os.path.join(results_folder, "data", "make-time.csv"),
    conda: "../envs/csvkit.yml"
    shell:
        """
        csvstack {input} > {output}
        """

rule makePlot:
    input:
        b = os.path.join(results_folder, "data", "make-time.csv"),
        q = os.path.join(results_folder, "data", "exe-time.csv"),
    output:
        b = os.path.join(results_folder, "plots", "index.pdf"),
        q = os.path.join(results_folder, "plots", "query.pdf"),
    conda: "../envs/results.yml"
    shell:
        """
        python workflow/scripts/plot_results.py {input.b} {input.q} {output.b} {output.q} {t}
        """
