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

nord_palette = ["#BF616A", "#D08770", "#EBCB8B", "#A3BE8C", "#88C0D0", "#81A1C1", "#5E81AC", "#B48EAD"]

idx_file_map = {
    "mupbwt_old": [f for f in idx_files if "old.ser" in f][0],
    "mupbwt_c": [f for f in idx_files if "new.ser" in f][0],
    "pbml": [f for f in idx_files if "pbml.ser" in f][0],
    "pbmlRecon": [f for f in idx_files if "pbmlRecon.ser" in f][0]
}

idx_data = []
for tool in idx_tools:
    bench_file = f"{res_dir}/benchmarks/index_{tool}.tsv"
    if os.path.exists(bench_file):
        df = pd.read_csv(bench_file, sep="\t")
        disk_size_mb = os.path.getsize(idx_file_map[tool]) / (1024 * 1024)
        
        idx_data.append({
            "Tool": tool,
            "Time (s)": df["s"].values[0],
            "Memory (MB)": df["max_rss"].values[0],
            "Disk Size (MB)": disk_size_mb
        })

idx_df = pd.DataFrame(idx_data)

if hasattr(snakemake.output, 'csv_idx'):
    idx_df.to_csv(snakemake.output.csv_idx, index=False)

fig, axes = plt.subplots(1, 3, figsize=(16, 5))
sns.set_theme(style="whitegrid")

sns.barplot(data=idx_df, x="Tool", y="Time (s)", hue="Tool", ax=axes[0], palette=nord_palette, legend=False)
axes[0].set_title("Index Build Time")
axes[0].set_ylabel("Seconds")
axes[0].tick_params(axis='x', rotation=45)

sns.barplot(data=idx_df, x="Tool", y="Memory (MB)", hue="Tool", ax=axes[1], palette=nord_palette, legend=False)
axes[1].set_title("Index Build RAM (Max RSS)")
axes[1].set_ylabel("Megabytes")
axes[1].tick_params(axis='x', rotation=45)

sns.barplot(data=idx_df, x="Tool", y="Disk Size (MB)", hue="Tool", ax=axes[2], palette=nord_palette, legend=False)
axes[2].set_title("Index Disk Size")
axes[2].set_ylabel("Megabytes")
axes[2].tick_params(axis='x', rotation=45)

if is_log:
    axes[0].set_yscale("log")
    axes[1].set_yscale("log")
    axes[2].set_yscale("log")

plt.tight_layout()
plt.savefig(snakemake.output.plot_idx, dpi=300)
plt.close()

query_data = []
for tool in query_tools:
    for n in sizes:
        bench_file = f"{res_dir}/benchmarks/query_{tool}_{n}.tsv"
        if os.path.exists(bench_file):
            df = pd.read_csv(bench_file, sep="\t")
            query_data.append({
                "Tool": tool,
                "Query Size": int(n),
                "Time (s)": df["s"].values[0],
                "Memory (MB)": df["max_rss"].values[0]
            })

query_df = pd.DataFrame(query_data)

if hasattr(snakemake.output, 'csv_query'):
    query_df.to_csv(snakemake.output.csv_query, index=False)

fig, axes = plt.subplots(1, 2, figsize=(14, 6))

sns.lineplot(data=query_df, x="Query Size", y="Time (s)", hue="Tool", marker="o", linewidth=2.5, ax=axes[0], palette=nord_palette)
axes[0].set_title(f"Query Time vs Number of Queries ({threads} Threads)")
axes[0].set_ylabel("Seconds")
axes[0].set_xlabel("Number of Queries")

sns.lineplot(data=query_df, x="Query Size", y="Memory (MB)", hue="Tool", marker="o", linewidth=2.5, ax=axes[1], legend=False, palette=nord_palette)
axes[1].set_title(f"Query RAM vs Number of Queries ({threads} Threads)")
axes[1].set_ylabel("Max RSS (MB)")
axes[1].set_xlabel("Number of Queries")

if is_log:
    axes[0].set_yscale("log")
    axes[1].set_yscale("log")

handles, labels = axes[0].get_legend_handles_labels()
axes[0].get_legend().remove()

plt.tight_layout()
fig.subplots_adjust(bottom=0.22)
fig.legend(handles, labels, loc='lower center', ncol=len(query_tools), bbox_to_anchor=(0.5, 0.02), frameon=False)

plt.savefig(snakemake.output.plot_query, dpi=300)
plt.close()
