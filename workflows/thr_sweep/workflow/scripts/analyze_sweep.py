import numpy as np
import pandas as pd

df = pd.read_csv(snakemake.input[0])
combo_meta = snakemake.params.combos

mean_df = df.groupby(["combo", "threshold"])["wall_s"].mean().reset_index()
cv_df = (
    df.groupby(["combo", "threshold"])["wall_s"]
    .agg(lambda s: s.std() / s.mean() if s.mean() else 0)
    .reset_index()
    .rename(columns={"wall_s": "cv"})
)
mean_df = mean_df.merge(cv_df, on=["combo", "threshold"])

combos = sorted(mean_df["combo"].unique(), key=lambda c: (combo_meta[c]["h"], combo_meta[c]["w"]))
thresholds = sorted(mean_df["threshold"].unique())

best = mean_df.loc[mean_df.groupby("combo")["wall_s"].idxmin()].set_index("combo")

lines = []
_reps = df.groupby(["combo", "threshold"]).size()
lines.append("# thr_sweep: analysis\n")
lines.append(
    "9 combos (4 chromosomes from panel_scaling, 2 query sizes on query_scaling's "
    f"150k panel, 3 tiers from scale_stress) x {df.threshold.nunique()} thresholds, "
    f"{_reps.min()}-{_reps.max()} reps per (combo, threshold), "
    "mode 0 only (the only mode where this threshold applies).\n"
)

lines.append("## Per-combo mean wall time (s) by threshold\n")
lines.append("Best (minimum) per row in `[brackets]`.\n")
header = (
    "combo".ljust(14) + "h".rjust(8) + "w".rjust(10) + "n".rjust(7) + "  "
    + "  ".join(f"thr={t}".rjust(12) for t in thresholds)
)
table_lines = [header]
for c in combos:
    row = mean_df[mean_df.combo == c].set_index("threshold")["wall_s"]
    best_t = best.loc[c, "threshold"]
    cells = []
    for t in thresholds:
        v = row.get(t, float("nan"))
        s = f"{v:.2f}"
        if t == best_t:
            s = f"[{s}]"
        cells.append(s.rjust(12))
    meta = combo_meta[c]
    table_lines.append(f"{c:<14}{meta['h']:>8}{meta['w']:>10}{meta['n']:>7}  " + "  ".join(cells))
lines.append("```\n" + "\n".join(table_lines) + "\n```\n")

regret_rows = []
for t in thresholds:
    regrets = []
    for c in combos:
        v = mean_df[(mean_df.combo == c) & (mean_df.threshold == t)]["wall_s"]
        if len(v) == 0:
            continue
        b = best.loc[c, "wall_s"]
        regrets.append((v.iloc[0] - b) / b)
    regret_rows.append(
        dict(
            threshold=t,
            avg_regret=sum(regrets) / len(regrets),
            max_regret=max(regrets),
            n_combos_optimal=sum(1 for r in regrets if r < 1e-9),
        )
    )
regret_df = pd.DataFrame(regret_rows)

lines.append("## Regret per threshold\n")
lines.append(
    "Relative slowdown vs. each combo's own best threshold, averaged "
    "(avg_regret) and worst-case (max_regret) across the 9 combos.\n"
)
lines.append(regret_df.to_markdown(index=False, floatfmt=(".0f", ".1%", ".1%", ".0f")) + "\n")

pts = regret_df.to_dict("records")
pareto = []
for p in pts:
    dominated = any(
        (q["avg_regret"] <= p["avg_regret"] and q["max_regret"] <= p["max_regret"])
        and (q["avg_regret"] < p["avg_regret"] or q["max_regret"] < p["max_regret"])
        for q in pts
        if q is not p
    )
    if not dominated:
        pareto.append(p)
pareto.sort(key=lambda p: p["avg_regret"])

lines.append("## Pareto front (avg_regret, max_regret)\n")
lines.append("Thresholds not dominated in both objectives simultaneously.\n")
for p in pareto:
    lines.append(
        f"- threshold={p['threshold']}: avg_regret={p['avg_regret']:.1%}, "
        f"max_regret={p['max_regret']:.1%}, optimal on {p['n_combos_optimal']}/{len(combos)} combos"
    )
lines.append("")

lines.append("## Does the optimal threshold track panel size?\n")
opt_tbl = []
for c in combos:
    meta = combo_meta[c]
    opt_tbl.append(dict(
        combo=c, h=meta["h"], w=meta["w"], n=meta["n"],
        opt_threshold=int(best.loc[c, "threshold"]),
    ))
opt_df = pd.DataFrame(opt_tbl)
lines.append(opt_df.to_markdown(index=False) + "\n")

def _corr(sub, xcol):
    if sub[xcol].nunique() < 3 or sub["opt_threshold"].nunique() < 2:
        return None
    x = sub[xcol].to_numpy(dtype=float)
    y = sub["opt_threshold"].to_numpy(dtype=float)
    r = np.corrcoef(x, y)[0, 1]
    slope, intercept = np.polyfit(x, y, 1)
    return dict(r=r, slope=slope, intercept=intercept)

panel_sub = opt_df[opt_df.combo.str.startswith("panel")]
stress_sub = opt_df[opt_df.combo.str.startswith("stress")]
q_sub = opt_df[opt_df.combo.str.startswith("q150k")]
all_sub = opt_df

lines.append("**Isolating w (panel_scaling, h fixed at 4000):** "
             f"optimal thresholds = {list(panel_sub.sort_values('w').opt_threshold)} "
             f"as w goes {list(panel_sub.sort_values('w').w)}.")
r_w = _corr(panel_sub, "w")
lines.append(f"  Pearson r(w, opt_threshold) = {r_w['r']:.2f}" if r_w else "  (not enough distinct values to correlate)")
lines.append("")

lines.append("**Isolating h (scale_stress, w fixed at ~1.25M):** "
             f"optimal thresholds = {list(stress_sub.sort_values('h').opt_threshold)} "
             f"as h goes {list(stress_sub.sort_values('h').h)}.")
r_h = _corr(stress_sub, "h")
lines.append(f"  Pearson r(h, opt_threshold) = {r_h['r']:.2f}" if r_h else "  (not enough distinct values to correlate)")
lines.append("")

lines.append("**Negative control (q150k, h/w fixed, only n varies):** "
             f"optimal thresholds = {list(q_sub.sort_values('n').opt_threshold)} "
             f"as n goes {list(q_sub.sort_values('n').n)} "
             "-- if these differ a lot, the threshold is sensitive to something "
             "other than panel geometry (e.g. noise, or a query-count effect worth separate study).")
lines.append("")

r_all_h = _corr(all_sub, "h")
r_all_w = _corr(all_sub, "w")
def describe(r, name, var):
    if r is None:
        return f"r({var}, opt_threshold) = n/a (not enough variation)"
    return f"r({var}, opt_threshold) = {r['r']:.2f} (fit: thr ~ {r['slope']:.2e}*{var} + {r['intercept']:.0f})"


lines.append(f"**Across all {len(combos)} combos:** " + describe(r_all_h, "h", "h") + "; " + describe(r_all_w, "w", "w"))
lines.append("")

if r_all_h and abs(r_all_h["r"]) > 0.5:
    pred_regrets = []
    for c in combos:
        meta = combo_meta[c]
        pred_t = max(0, round(r_all_h["slope"] * meta["h"] + r_all_h["intercept"]))
        nearest_t = min(thresholds, key=lambda t: abs(t - pred_t))
        v = mean_df[(mean_df.combo == c) & (mean_df.threshold == nearest_t)]["wall_s"]
        if len(v):
            b = best.loc[c, "wall_s"]
            pred_regrets.append((v.iloc[0] - b) / b)
    if pred_regrets:
        lines.append(f"**If we used this h-linear fit as an adaptive default** (snapped to the nearest "
                      f"tested threshold per combo): avg_regret={sum(pred_regrets)/len(pred_regrets):.1%}, "
                      f"max_regret={max(pred_regrets):.1%} -- compare to the best single constant's "
                      f"regret numbers below.\n")
else:
    lines.append("No h/w correlation strong enough (|r|>0.5) to justify a size-based adaptive "
                 "default over a single fixed constant, based on this data.\n")

best_avg = min(pareto, key=lambda p: p["avg_regret"])
best_max = min(pareto, key=lambda p: p["max_regret"])
balanced = min(pareto, key=lambda p: p["avg_regret"] + p["max_regret"])
chosen = int(snakemake.params.chosen)
current = regret_df[regret_df.threshold == chosen].iloc[0]

lines.append("## Recommendation\n")
lines.append(f"- Best average-case: **{best_avg['threshold']}** "
              f"(avg_regret={best_avg['avg_regret']:.1%}, max_regret={best_avg['max_regret']:.1%})")
lines.append(f"- Best worst-case: **{best_max['threshold']}** "
              f"(avg_regret={best_max['avg_regret']:.1%}, max_regret={best_max['max_regret']:.1%})")
lines.append(f"- Balanced pick: **{balanced['threshold']}** "
              f"(avg_regret={balanced['avg_regret']:.1%}, max_regret={balanced['max_regret']:.1%})")
lines.append(f"- Current default ({chosen}): avg_regret={current['avg_regret']:.1%}, max_regret={current['max_regret']:.1%}")

with open(snakemake.output[0], "w") as f:
    f.write("\n".join(lines) + "\n")
