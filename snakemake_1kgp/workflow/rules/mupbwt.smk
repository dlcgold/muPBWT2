rule makeMupbwt:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
    output:
        ser = os.path.join(output_folder, "mupbwt", "{chr}", "{chr}.ser"),
    log:
        log = os.path.join(output_folder, "mupbwt", "{chr}", "make.log"),
        time = os.path.join(output_folder, "mupbwt", "{chr}", "make.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /usr/bin/time --verbose -o {log.time} mupbwt -i {input.panel} -s {output.ser} &> {log.log}
        """
        
rule runMupbwt:
    input:
        mupbwt = os.path.join(output_folder, "mupbwt", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"),
    output:
        res = os.path.join(output_folder, "mupbwt", "{chr}", "output.txt"),
    log:
        log = os.path.join(output_folder, "mupbwt", "{chr}", "exe.log"),
        time = os.path.join(output_folder, "mupbwt", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        OMP_NUM_THREADS=1 /usr/bin/time --verbose -o {log.time}  mupbwt -l {input.mupbwt} -q {input.query} -o {output.res} &> {log.log}
        """

rule makeMupbwtc:
    input:
        panel = os.path.join(input_folder, "{chr}", "panel_{chr}.bcf"),
    output:
        ser = os.path.join(output_folder, "mupbwtc", "{chr}", "{chr}.ser"),
    log:
        log = os.path.join(output_folder, "mupbwtc", "{chr}", "make.log"),
        time = os.path.join(output_folder, "mupbwtc", "{chr}", "make.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        /usr/bin/time --verbose -o {log.time} {mupbwtc} index -i {input.panel} -o {output.ser} &> {log.log}
        """
        
rule runMupbwtc:
    input:
        mupbwt = os.path.join(output_folder, "mupbwtc", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"),
    output:
        res = os.path.join(output_folder, "mupbwtc", "{chr}", "output.txt"),
    log:
        log = os.path.join(output_folder, "mupbwtc", "{chr}", "exe.log"),
        time = os.path.join(output_folder, "mupbwtc", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    shell:
        """
        OMP_NUM_THREADS=1 /usr/bin/time --verbose -o {log.time} {mupbwtc} query -i {input.mupbwt} -q {input.query} -t 1 > {output.res} 2> {log.log}
        """

rule runMupbwtT:
    input:
        mupbwt = os.path.join(output_folder, "mupbwt", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"),
    output:
        res = os.path.join(output_folder, "mupbwt_{t}", "{chr}", "output.txt"),
    log:
        log = os.path.join(output_folder, "mupbwt_{t}", "{chr}", "exe.log"),
        time = os.path.join(output_folder, "mupbwt_{t}", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    resources:
        load=25
    shell:
        """
        OMP_NUM_THREADS={t} /usr/bin/time --verbose -o {log.time}  mupbwt -l {input.mupbwt} -q {input.query} -o {output.res} &> {log.log}
        """
rule runMupbwtc12:
    input:
        mupbwt = os.path.join(output_folder, "mupbwtc", "{chr}", "{chr}.ser"),
        query = os.path.join(input_folder, "{chr}", "query_{chr}.bcf"),
    output:
        res = os.path.join(output_folder, "mupbwtc_{t}", "{chr}", "output.txt"),
    log:
        log = os.path.join(output_folder, "mupbwtc_{t}", "{chr}", "exe.log"),
        time = os.path.join(output_folder, "mupbwtc_{t}", "{chr}", "exe.time"),
    conda: "../envs/mupbwt.yml"
    resources:
        load=25
    shell:
        """
        OMP_NUM_THREADS={t} /usr/bin/time --verbose -o {log.time} {mupbwtc} query -i {input.mupbwt} -q {input.query} -t {t} > {output.res} 2> {log.log}
        """


