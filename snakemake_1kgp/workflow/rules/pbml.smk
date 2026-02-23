rule makepbml:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
    output:
        ser = os.path.join(output_folder, "pbml", "{chr}", "{chr}.ser"),
    log:
        log = os.path.join(output_folder, "pbml", "{chr}", "make.log"),
        time = os.path.join(output_folder, "pbml", "{chr}", "make.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {pbml} index -p {input.panel} -i {output.ser} &> {log.log}
        """

rule runPbml:
    input:
        panel = os.path.join(output_folder, "pbml", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbml", "{chr}", "{chr}.txt"),
    log:
        log = os.path.join(output_folder, "pbml", "{chr}", "full.log"),
        time = os.path.join(output_folder, "pbml", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {pbml} query -i {input.panel} -q {input.query} -o {output.out} -t 1 &> {log.log}
        """

rule runPbmlM:
    input:
        panel = os.path.join(output_folder, "pbml", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbml_{t}", "{chr}", "{chr}.txt"),
    log:
        log = os.path.join(output_folder, "pbml_{t}", "{chr}", "full.log"),
        time = os.path.join(output_folder, "pbml_{t}", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    resources:
        load=25
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {pbml} query -i {input.panel} -q {input.query} -o {output.out} -t {t} &> {log.log}
        """

rule makepbml2:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
    output:
        ser = os.path.join(output_folder, "pbmlRecon", "{chr}", "{chr}.ser"),
    log:
        log = os.path.join(output_folder, "pbmlRecon", "{chr}", "make.log"),
        time = os.path.join(output_folder, "pbmlRecon", "{chr}", "make.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {pbml}Recon index -p {input.panel} -i {output.ser} &> {log.log}
        """
          
rule runPbml2:
    input:
        panel = os.path.join(output_folder, "pbmlRecon", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbmlRecon", "{chr}", "{chr}.txt"),
    log:
        log = os.path.join(output_folder, "pbmlRecon", "{chr}", "full.log"),
        time = os.path.join(output_folder, "pbmlRecon", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {pbml}Recon query -i {input.panel} -q {input.query} -o {output.out} -t 1 &> {log.log}
        """

rule runPbmlM2:
    input:
        panel = os.path.join(output_folder, "pbmlRecon", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"), 
    output:
        out = os.path.join(output_folder, "pbmlRecon_{t}", "{chr}", "{chr}.txt"),
    log:
        log = os.path.join(output_folder, "pbmlRecon_{t}", "{chr}", "full.log"),
        time = os.path.join(output_folder, "pbmlRecon_{t}", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    resources:
        load=25
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {pbml}Recon query -i {input.panel} -q {input.query} -o {output.out} -t {t} &> {log.log}
        """
