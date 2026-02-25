import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os

idx_tools = snakemake.params.idx_tools
query_tools = snakemake.params.query_tools
sizes = snakemake.params.sizes
idx_files = snakemake.input.idx_files
res_dir = snakemake.params.res_dir
is_log = snakemake.params.log_scale
threads = snakemake.params.threads

tool_map = {
    "mupbwt_old": "mupbwt",
    "mupbwt_c": "mupbwt2",
    "mupbwt_c_std": "mupbwt2 (mupbwt/query in RAM)",
    "mupbwt_c_light": "mupbwt2 (query in Ram)",
    "mupbwt_c_q": "mupbwt2 (mupbwt in Ram)",
    "mupbwt_c_batch": "mupbwt2 (mupbwt/query online)",
    "pbml": "PBML",
    "pbmlRecon": "PBML with PA reconstruction",
}

nord_palette = [
    "#BF616A",
    "#D08770",
    "#A3BE8C",
    "#88C0D0",
    "#EBCB8B",
    "#81A1C1",
    "#5E81AC",
    "#B48EAD",
]

idx_file_map = {
    "mupbwt_old": [f for f in idx_files if "old.ser" in f][0],
    "mupbwt_c": [f for f in idx_files if "new.ser" in f][0],
    "pbml": [f for f in idx_files if "pbml.ser" in f][0],
    "pbmlRecon": [f for f in idx_files if "pbmlRecon.ser" in f][0],
}

idx_data = []
for tool in idx_tools:
    bench_file = f"{res_dir}/benchmarks/index_{tool}.tsv"
    if os.path.exists(bench_file):
        df = pd.read_csv(bench_file, sep="\t")
        disk_size_mb = os.path.getsize(idx_file_map[tool]) / (1024 * 1024)
        idx_data.append(
            {
                "Tool": tool_map.get(tool, tool),
                "Time (s)": df["s"].values[0],
                "Memory (MB)": df["max_rss"].values[0],
                "Disk Size (MB)": disk_size_mb,
            }
        )

idx_df = pd.DataFrame(idx_data)
if hasattr(snakemake.output, "csv_idx"):
    idx_df.to_csv(snakemake.output.csv_idx, index=False)

fig, axes = plt.subplots(1, 3, figsize=(16, 5))
sns.set_theme(style="whitegrid")

for i, (y_col, title) in enumerate(
    zip(
        ["Time (s)", "Memory (MB)", "Disk Size (MB)"],
        ["Time", "RAM (Max RSS)", "Disk Size"],
    )
):
    sns.barplot(
        data=idx_df,
        x="Tool",
        y=y_col,
        hue="Tool",
        ax=axes[i],
        palette=nord_palette,
        legend=False,
    )
    axes[i].set_title(f"Index Build {title}")
    axes[i].tick_params(axis="x", rotation=45)
    if is_log:
        axes[i].set_yscale("log")

plt.tight_layout()
plt.savefig(snakemake.output.plot_idx, dpi=300)
plt.close()

query_data = []
for tool in query_tools:
    for n in sizes:
        bench_file = f"{res_dir}/benchmarks/query_{tool}_{n}.tsv"
        if os.path.exists(bench_file):
            df = pd.read_csv(bench_file, sep="\t")
            query_data.append(
                {
                    "Tool": tool_map.get(tool, tool),
                    "Query Size": int(n),
                    "Time (s)": df["s"].values[0],
                    "Memory (MB)": df["max_rss"].values[0],
                }
            )

query_df = pd.DataFrame(query_data)
if hasattr(snakemake.output, "csv_query"):
    query_df.to_csv(snakemake.output.csv_query, index=False)

query_df["Query Size Cat"] = query_df["Query Size"].astype(str)

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

for i, (y_col, title) in enumerate(zip(["Time (s)", "Memory (MB)"], ["Time", "RAM"])):
    sns.lineplot(
        data=query_df,
        x="Query Size Cat",
        y=y_col,
        hue="Tool",
        marker="o",
        linewidth=2.5,
        ax=axes[i],
        palette=nord_palette,
        sort=False,
        legend=(i == 0),
    )
    axes[i].set_title(f"Query {title} ({threads} Threads)")
    axes[i].set_xlabel("Number of Queries")
    if is_log:
        axes[i].set_yscale("log")

handles, labels = axes[0].get_legend_handles_labels()
axes[0].get_legend().remove()

plt.tight_layout()
fig.subplots_adjust(bottom=0.28)
fig.legend(
    handles,
    labels,
    loc="lower center",
    ncol=4,
    bbox_to_anchor=(0.5, 0.02),
    frameon=False,
)

plt.savefig(snakemake.output.plot_query, dpi=300)
plt.close()
