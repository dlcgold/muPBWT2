import pandas as pd
import matplotlib.pyplot as plt
import sys
import os


def create_plots(make_csv_path, exe_csv_path, make_out, exe_out, t):
    tool_map = {
        "mupbwt": "mupbwt",
        "mupbwtc": "mupbwt2",
        "pbml": "PBML",
        "pbmlRecon": "PBMLRecon",
        f"mupbwt_{t}": f"mupbwt with {t} threads",
        f"mupbwtc_{t}": f"mupbwt2 with {t} threads",
        f"pbml_{t}": f"PBML with {t} threads",
        f"pbmlRecon_{t}": f"PBMLRecon with {t} threads",
    }

    def load_and_prepare(path):
        if not os.path.exists(path):
            print(f"Error: File {path} not found.")
            sys.exit(1)
        df = pd.read_csv(path)
        df["tool_label"] = df["tool"].map(tool_map)
        df["max_mem_mb"] = df["max_mem"] / 1024.0
        return df

    df_make = load_and_prepare(make_csv_path)
    df_exe = load_and_prepare(exe_csv_path)

    def generate_figure(df, title, filename):
        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10), sharex=True)
        fig.suptitle(title, fontsize=16)

        tools = df["tool_label"].unique()
        for tool in tools:
            subset = df[df["tool_label"] == tool].sort_values("panel", ascending=False)
            ax1.plot(subset["panel"], subset["wall_clock"], marker="o", label=tool)
            ax2.plot(subset["panel"], subset["max_mem_mb"], marker="o", label=tool)

        ax1.set_ylabel("Wall clock (seconds)")
        ax1.legend(loc="best")
        ax1.grid(True, linestyle="--", alpha=0.6)
        #ax1.semilogy()

        ax2.set_ylabel("Max mem (MB)")
        ax2.set_xlabel("chr")
        ax2.grid(True, linestyle="--", alpha=0.6)

        all_panels = sorted(df["panel"].unique(), reverse=True)
        ax2.set_xticks(all_panels)
        ax2.set_xticklabels(all_panels)
        ax2.set_xlim(max(all_panels) + 0.5, min(all_panels) - 0.5)
        #ax2.semilogy()
        plt.tight_layout(rect=[0, 0.03, 1, 0.95])
        plt.savefig(filename, dpi=500)
        print(f"Successfully saved {filename}")

    generate_figure(df_make, "Indexing performance", make_out)

    n_q = df_exe["n_query"].iloc[0] if not df_exe.empty else 0
    exe_title = f"querying performances (with {n_q} queries)"
    generate_figure(df_exe, exe_title, exe_out)


if __name__ == "__main__":
    if len(sys.argv) < 3:
        print("Usage: python plot_performance.py <make_csv> <exe_csv>")
    else:
        create_plots(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5])
