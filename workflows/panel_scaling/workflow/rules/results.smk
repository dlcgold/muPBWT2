rule aggregate_metrics:
    input:
        query = expand(BENCH + "/{case}/{stem}_rep{rep}.timev", case=CASES, rep=REPS,
                       stem=VARIANTS + ["mupbwt_cpp", "pbml", "pbwt_durbin"]),
        index = expand(BENCH + "/{panel}/{stem}_rep{rep}.timev", panel=PANELS, rep=REPS,
                       stem=["index_mupbwtc", "index_mupbwt_cpp", "index_pbml", "index_pbwt_durbin"]),
        convert = expand(BENCH + "/{qid}/index_pbwt_durbin_query_rep{rep}.timev", qid=QUERIES, rep=REPS)
    output:
        csv = RESULTS + "/query_metrics.csv",
        index_csv = RESULTS + "/index_metrics.csv"
    conda: "../envs/python.yaml"
    script: "../scripts/aggregate_metrics.py"

rule make_bar_plots:
    input:
        csv = RESULTS + "/query_metrics.csv",
        index_csv = RESULTS + "/index_metrics.csv"
    output:
        index = RESULTS + "/index_vs_others_bar.png",
        index_log = RESULTS + "/index_vs_others_bar_logscale.png",
        index_symlog = RESULTS + "/index_vs_others_bar_symlog.png",
        modes = RESULTS + "/opt_modes_thr60_bar_v2.png",
        modes_log = RESULTS + "/opt_modes_thr60_bar_v2_logscale.png",
        modes_symlog = RESULTS + "/opt_modes_thr60_bar_v2_symlog.png",
        vs_others = RESULTS + "/opt_vs_others_thr60_bar_v2.png",
        vs_others_log = RESULTS + "/opt_vs_others_thr60_bar_v2_logscale.png",
        vs_others_symlog = RESULTS + "/opt_vs_others_thr60_bar_v2_symlog.png"
    conda: "../envs/plots.yaml"
    script: "../scripts/make_bar_plots.py"
