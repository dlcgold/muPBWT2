import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

plt.rcParams["hatch.linewidth"] = 1.0
ELSEWHERE_HATCH = "////"
ELSEWHERE_LABEL = "index built on another machine"

plot = snakemake.config["plot"]
group_col = plot["group_col"]
x_order = [str(v) for v in plot["x_order"]]
x_labels = [str(v) for v in plot["x_labels"]]
x_axis_title = plot["x_axis_title"]
exclude_from_plot = plot["exclude_from_plot"]
panel_order = list(snakemake.config["panels"])
panel_labels = x_labels if len(panel_order) == len(x_order) else panel_order

df = pd.read_csv(snakemake.input.csv)
df[group_col] = df[group_col].astype(str)
if "Status" not in df.columns:
    df["Status"] = "ok"


def elsewhere_col(frame):
    if "IndexBuiltElsewhere" not in frame.columns:
        return pd.Series(False, index=frame.index)
    return frame["IndexBuiltElsewhere"].astype(str).str.lower() == "true"


df["Elsewhere"] = elsewhere_col(df)

for tool, bad_values in exclude_from_plot.items():
    bad_values = {str(v) for v in bad_values}
    df = df[~((df["Tool"] == tool) & (df[group_col].isin(bad_values)))]

PALETTE = {
    "mupbwtc_new_phi": "#D55E00",
    "mupbwtc_new_phi_V": "#56B4E9",
    "mupbwtc_new_phi_U": "#882255",
    "mupbwtc_new_phi_V_U": "#332288",
    "mupbwtc_opt_light": "#999999",
    "mupbwtc_opt_q": "#009E73",
    "mupbwtc_opt_batch": "#E69F00",
    "pbml": "#0072B2",
    "mupbwt_cpp": "#000000",
    "pbwt_durbin": "#F0E442",
}

MODES_TOOLS = [
    "mupbwtc_new_phi", "mupbwtc_new_phi_U", "mupbwtc_new_phi_V", "mupbwtc_new_phi_V_U",
    "mupbwtc_opt_light", "mupbwtc_opt_q", "mupbwtc_opt_batch",
]
MODES_LABELS = {
    "mupbwtc_new_phi": r"$\mu$-PBWT2 $mode$ 0",
    "mupbwtc_new_phi_U": r"$\mu$-PBWT2 $mode$ 0 (unsorted)",
    "mupbwtc_new_phi_V": r"$\mu$-PBWT2 $mode$ 0 (scan-view)",
    "mupbwtc_new_phi_V_U": r"$\mu$-PBWT2 $mode$ 0 (scan-view, unsorted)",
    "mupbwtc_opt_light": r"$\mu$-PBWT2 $mode$ 1",
    "mupbwtc_opt_q": r"$\mu$-PBWT2 $mode$ 2",
    "mupbwtc_opt_batch": r"$\mu$-PBWT2 $mode$ 3",
}
MODES_COLORS = {k: PALETTE[k] for k in MODES_TOOLS}

VS_TOOLS = [
    "mupbwtc_new_phi", "mupbwtc_new_phi_U", "mupbwtc_new_phi_V", "mupbwtc_new_phi_V_U",
    "pbml", "mupbwt_cpp", "pbwt_durbin",
]
VS_LABELS = {
    "mupbwtc_new_phi": r"$\mu$-PBWT2 $mode$ 0",
    "mupbwtc_new_phi_U": r"$\mu$-PBWT2 $mode$ 0 (unsorted)",
    "mupbwtc_new_phi_V": r"$\mu$-PBWT2 $mode$ 0 (scan-view)",
    "mupbwtc_new_phi_V_U": r"$\mu$-PBWT2 $mode$ 0 (scan-view, unsorted)",
    "pbml": "PBML",
    "mupbwt_cpp": r"$\mu$-PBWT",
    "pbwt_durbin": "PBWT",
}
VS_COLORS = {k: PALETTE[k] for k in VS_TOOLS}


def grouped_bar(df, tool_col, x_col, x_order, x_labels, x_axis_title, kind,
                tool_order, labels, colors, outpath, scale="linear"):
    tool_order = [t for t in tool_order if (df[tool_col] == t).any()]
    ok = df[df["Status"] == "ok"]
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    any_elsewhere = [False]
    n = len(tool_order)
    width = 0.8 / n
    x = np.arange(len(x_order))
    for ax, metric, metric_title in [
        (axes[0], "max_rss_mb", f"{kind} RAM (MB)"),
        (axes[1], "time_s", f"{kind} Time (s)"),
    ]:
        failed, elsewhere_slots, plotted = [], [], []
        for i, tool in enumerate(tool_order):
            sub = ok[ok[tool_col] == tool]
            means, stds, hatched = [], [], []
            for xv in x_order:
                rows = sub[sub[x_col] == xv]
                vals = rows[metric]
                means.append(vals.mean() if len(vals) else np.nan)
                stds.append(vals.std() if len(vals) > 1 else 0)
                hatched.append(bool(rows["Elsewhere"].any()))
            plotted += [m for m in means if m > 0]
            offset = (i - (n - 1) / 2) * width
            bars = ax.bar(x + offset, means, width, yerr=stds, capsize=2,
                          color=colors[tool], error_kw=dict(elinewidth=1))
            for patch, h in zip(bars.patches, hatched):
                if h:
                    patch.set_facecolor("white")
                    patch.set_edgecolor(colors[tool])
                    patch.set_hatch(ELSEWHERE_HATCH)
                    any_elsewhere[0] = True
            for j, xv in enumerate(x_order):
                ran = df[(df[tool_col] == tool) & (df[x_col] == xv)]
                if np.isnan(means[j]):
                    if tool_col == "Step" and ran["Elsewhere"].any():
                        elsewhere_slots.append(x[j] + offset)
                    else:
                        failed.append(x[j] + offset)
        decade = 10 ** np.floor(np.log10(min(plotted))) if plotted else 1
        scale_note = {"linear": "", "log": " (log scale)", "symlog": " (symlog scale)"}[scale]
        if scale == "log":
            ax.set_yscale("log")
            ax.set_ylim(bottom=decade)
        else:
            if scale == "symlog":
                ax.set_yscale("symlog", linthresh=decade)
            ax.set_ylim(bottom=0)
        ax.set_title(metric_title + scale_note)
        for xf in failed:
            ax.text(xf, 0.01, "mem. limit", transform=ax.get_xaxis_transform(),
                    rotation=90, ha="center", va="bottom", fontsize=7, color="dimgray")
        for xf in elsewhere_slots:
            ax.text(xf, 0.01, "built elsewhere", transform=ax.get_xaxis_transform(),
                    rotation=90, ha="center", va="bottom", fontsize=7, color="dimgray",
                    style="italic")
        ax.set_xticks(x)
        ax.set_xticklabels(x_labels)
        ax.set_xlabel(x_axis_title)
        ax.set_ylabel(metric_title + scale_note)
        ax.grid(True, axis="y", color="lightgray", linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)

    handles = [Patch(facecolor=colors[t], label=labels[t]) for t in tool_order]
    if any_elsewhere[0]:
        handles.append(Patch(facecolor="white", edgecolor="dimgray",
                             hatch=ELSEWHERE_HATCH, label=ELSEWHERE_LABEL))
    plt.tight_layout()
    fig.canvas.draw()
    x0 = axes[0].get_position().x0
    x1 = axes[1].get_position().x1
    leg = None
    fs = 13
    for _ in range(3):
        if leg is not None:
            leg.remove()
        leg = fig.legend(handles=handles, loc="lower center", ncol=len(handles),
                         frameon=False, fontsize=fs, columnspacing=1.2, handlelength=1.4,
                         handletextpad=0.5, bbox_to_anchor=((x0 + x1) / 2, -0.085))
        fig.canvas.draw()
        w = leg.get_window_extent().transformed(fig.transFigure.inverted()).width
        fs = min(fs * (x1 - x0) / w, 15)
    plt.savefig(outpath, dpi=300, bbox_inches="tight")
    plt.close(fig)


q = dict(df=df, tool_col="Tool", x_col=group_col, x_order=x_order, x_labels=x_labels,
         x_axis_title=x_axis_title, kind="Query")
SCALES = [("linear", ""), ("log", "_log"), ("symlog", "_symlog")]
for scale, suffix in SCALES:
    grouped_bar(**q, tool_order=MODES_TOOLS, labels=MODES_LABELS, colors=MODES_COLORS,
                outpath=snakemake.output["modes" + suffix], scale=scale)
    grouped_bar(**q, tool_order=VS_TOOLS, labels=VS_LABELS, colors=VS_COLORS,
                outpath=snakemake.output["vs_others" + suffix], scale=scale)

INDEX_TOOLS = ["index_mupbwtc", "index_pbml", "index_mupbwt_cpp", "index_pbwt_durbin"]
INDEX_LABELS = {
    "index_mupbwtc": r"$\mu$-PBWT2",
    "index_pbml": "PBML",
    "index_mupbwt_cpp": r"$\mu$-PBWT",
    "index_pbwt_durbin": "PBWT",
}
INDEX_COLORS = {
    "index_mupbwtc": VS_COLORS["mupbwtc_new_phi"],
    "index_pbml": VS_COLORS["pbml"],
    "index_mupbwt_cpp": VS_COLORS["mupbwt_cpp"],
    "index_pbwt_durbin": VS_COLORS["pbwt_durbin"],
}
idf = pd.read_csv(snakemake.input.index_csv)
idf["Id"] = idf["Id"].astype(str)
idf["Elsewhere"] = elsewhere_col(idf)
ix = dict(df=idf, tool_col="Step", x_col="Id",
          x_order=[str(v) for v in panel_order],
          x_labels=[str(v) for v in panel_labels],
          x_axis_title=x_axis_title, kind="Index",
          tool_order=INDEX_TOOLS, labels=INDEX_LABELS, colors=INDEX_COLORS)
for scale, suffix in SCALES:
    grouped_bar(**ix, outpath=snakemake.output["index" + suffix], scale=scale)
print("wrote all 9 figures")
