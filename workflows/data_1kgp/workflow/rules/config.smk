import os
import yaml


def prune(value):
    if isinstance(value, dict):
        pruned = {k: prune(v) for k, v in value.items()}
        return {k: v for k, v in pruned.items() if v not in (None, "", {})}
    return value


def merge(base, extra):
    for key, value in extra.items():
        if isinstance(value, dict):
            merge(base.setdefault(key, {}), value)
        else:
            base[key] = value


def resolve(value):
    if isinstance(value, dict):
        return {k: resolve(v) for k, v in value.items()}
    if isinstance(value, list):
        return [resolve(v) for v in value]
    if isinstance(value, str):
        for key in ("data_dir", "work_dir", "results_dir", "tools_dir"):
            value = value.replace("{" + key + "}", str(config[key]))
    return value


GLOBAL_CONFIG = os.path.join(workflow.basedir, "..", "..", "config.yaml")
if os.path.exists(GLOBAL_CONFIG):
    merge(config, prune(yaml.safe_load(open(GLOBAL_CONFIG)) or {}))
config.update(resolve(dict(config)))

TOOLS = config.get("tools", {})
EXE = {name: tool["exe"] for name, tool in TOOLS.items() if "exe" in tool}
TOOLS_SRC = config["tools_src_dir"]
POOLS_DIR = config["pools_dir"]
RAW = config["raw_dir"]
MEM_GB = int(config["mem_cap_gb"])
CAP_KB = MEM_GB * 1024 * 1024
