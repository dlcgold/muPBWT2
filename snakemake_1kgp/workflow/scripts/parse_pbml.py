import sys
import csv
import re


def main():

    args = sys.argv[1:]
    samples, sites, panel, n_query, tool = args[0], args[1], args[2], args[3], args[4]
    build_file, query_file = args[5], args[6]

    fieldnames = [
        "samples",
        "sites",
        "panel",
        "n_query",
        "tool",
        "variant",
        "user_time",
        "sys_time",
        "max_mem",
        "time_measure",
    ]

    res_build = {
        "samples": samples,
        "sites": sites,
        "panel": panel,
        "n_query": n_query,
        "tool": tool,
        "variant": "unknown",
    }
    res_query = res_build.copy()

    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue

        if "Built PBWTs" in line:
            match = re.search(r"in ([\d.]+)s", line)
            if match:
                res_build["time_measure"] = match.group(1)

        elif "Queried in" in line:
            match = re.search(r"in ([\d.]+)s", line)
            if match:
                res_query["time_measure"] = match.group(1)

        elif ":" in line:
            tokens = line.split(":", 1)
            key = tokens[0].strip()
            val = tokens[1].strip()

            if key == "Command being timed":
                cmd = val
                variant = "unknown"
                if "/rlpbwt" in cmd:
                    if "-N" in cmd:
                        variant = "naive"
                    elif "-B" in cmd:
                        variant = "bitvectors"
                elif "/pbwt" in cmd:
                    if "-matchNaive" in cmd:
                        variant = "original"
                    elif "-matchIndexed" in cmd:
                        variant = "indexed"

                res_build["variant"] = variant
                res_query["variant"] = variant

            elif key == "User time (seconds)":
                res_build["user_time"] = res_query["user_time"] = float(val)
            elif key == "System time (seconds)":
                res_build["sys_time"] = res_query["sys_time"] = float(val)
            elif key == "Maximum resident set size (kbytes)":
                res_build["max_mem"] = res_query["max_mem"] = int(val)

    with open(build_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow(res_build)

    with open(query_file, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerow(res_query)


if __name__ == "__main__":
    main()
