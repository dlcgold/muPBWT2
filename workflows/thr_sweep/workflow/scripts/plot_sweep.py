import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

combo_meta = snakemake.params.combos
chosen = int(snakemake.params.chosen)

df = pd.read_csv(snakemake.input[0])
mean_df = df.groupby(["combo", "threshold"])["wall_s"].mean().reset_index()
combos = sorted(mean_df["combo"].unique(), key=lambda c: (combo_meta[c]["h"], combo_meta[c]["w"]))
thresholds = sorted(mean_df["threshold"].unique())

def _logx(t):
    return max(t, 1)

fig, ax = plt.subplots(figsize=(9, 6))
cmap = plt.get_cmap("tab10")
for i, c in enumerate(combos):
    row = mean_df[mean_df.combo == c].set_index("threshold")["wall_s"].reindex(thresholds)
    meta = combo_meta[c]
    label = f"{c} (h={meta['h']:,}, w={meta['w']:,}, n={meta['n']})"
    ax.plot([_logx(t) for t in thresholds], row.values, marker="o", label=label, color=cmap(i % 10))
ax.set_xscale("log")
ax.axvline(_logx(chosen), color="black", linestyle="--", linewidth=1, label=f"chosen thr={chosen}")
ax.set_xlabel("Threshold (--thr, log scale; 0 shown at x=1)")
ax.set_ylabel("Mean wall time (s)")
ax.set_title("thr_sweep: query time vs. walk-vs-scan threshold, per combo")
ax.grid(True, which="both", color="lightgray", linewidth=0.6, zorder=0)
ax.set_axisbelow(True)
ax.legend(fontsize=7, loc="upper right")
plt.tight_layout()
plt.savefig(snakemake.output.raw, dpi=300, bbox_inches="tight")
plt.close(fig)

best = mean_df.loc[mean_df.groupby("combo")["wall_s"].idxmin()].set_index("combo")
regret_rows = []
for t in thresholds:
    regrets = []
    for c in combos:
        v = mean_df[(mean_df.combo == c) & (mean_df.threshold == t)]["wall_s"]
        if len(v) == 0:
            continue
        b = best.loc[c, "wall_s"]
        regrets.append((v.iloc[0] - b) / b)
    regret_rows.append(dict(threshold=t, avg_regret=sum(regrets) / len(regrets), max_regret=max(regrets)))
regret_df = pd.DataFrame(regret_rows)

fig, ax = plt.subplots(figsize=(8, 5.5))
ax.plot([_logx(t) for t in regret_df.threshold], regret_df.avg_regret * 100, marker="o", label="avg regret", color="#1f77b4")
ax.plot([_logx(t) for t in regret_df.threshold], regret_df.max_regret * 100, marker="s", label="max regret", color="#d62728")
ax.axvline(_logx(chosen), color="black", linestyle="--", linewidth=1, label=f"chosen thr={chosen}")
ax.set_xscale("log")
ax.set_xlabel("Threshold (--thr, log scale; 0 shown at x=1)")
ax.set_ylabel("Relative slowdown vs. each combo's own best threshold (%)")
ax.set_title("thr_sweep: regret vs. threshold (robust-default selection)")
ax.grid(True, which="both", color="lightgray", linewidth=0.6, zorder=0)
ax.set_axisbelow(True)
ax.legend()
plt.tight_layout()
plt.savefig(snakemake.output.regret, dpi=300, bbox_inches="tight")
plt.close(fig)

print("wrote sweep_raw_times.png and sweep_regret.png")
