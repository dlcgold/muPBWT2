import os, resource, signal, subprocess, sys, time

HARD_AS = 17 * 1024 ** 3
MIN_AVAIL_KB = 1536 * 1024
POLL = 0.02

def avail_kb():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1])
    return 1 << 40

def prepare():
    os.setsid()
    resource.setrlimit(resource.RLIMIT_AS, (HARD_AS, HARD_AS))
    with open("/proc/self/oom_score_adj", "w") as f:
        f.write("1000")

def children(pid):
    out = []
    try:
        with open(f"/proc/{pid}/task/{pid}/children") as f:
            kids = [int(x) for x in f.read().split()]
    except OSError:
        return out
    for k in kids:
        out.append(k)
        out.extend(children(k))
    return out

def rss_kb(pid):
    try:
        with open(f"/proc/{pid}/status") as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1])
    except OSError:
        pass
    return 0

cap_kb = int(float(sys.argv[1]) * 1024 * 1024)
timev = sys.argv[2]
cmd = sys.argv[3:]
proc = subprocess.Popen(["/usr/bin/time", "-v", "-o", timev] + cmd, preexec_fn=prepare,
                        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
peak = 0
exceeded = False
reason = 'within_cap'
while proc.poll() is None:
    tree = [proc.pid] + children(proc.pid)
    total = sum(rss_kb(p) for p in tree)
    peak = max(peak, total)
    low = avail_kb() < MIN_AVAIL_KB
    if total > cap_kb or low:
        exceeded = True
        reason = 'rss_cap_exceeded' if total > cap_kb else 'system_memory_low'
        os.killpg(os.getpgid(proc.pid), signal.SIGKILL)
        break
    time.sleep(POLL)
proc.wait()
with open(timev, "a") as f:
    f.write(f"\tWatchdog peak RSS (kbytes): {peak}\n")
    f.write(f"\tWatchdog status: {reason}\n")
