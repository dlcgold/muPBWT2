STEMS = ["mode0", "mode0_V", "mode3", "mupbwt_cpp", "pbml", "pbwt_durbin"]


rule cpu_table:
    input:
        [c["bench_dir"] + "/" + stem + "_rep" + str(r) + ".timev"
         for c in CASES.values() for stem in STEMS for r in REPS]
    output:
        tex = TABLES + "/cpu_time.tex",
        csv = TABLES + "/cpu_time.csv"
    conda: "../envs/python.yaml"
    script: "../scripts/make_cpu_table.py"
