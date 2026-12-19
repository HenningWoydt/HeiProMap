#!/usr/bin/env python3
"""Hardware counters (instructions, cycles, branch misses) of whole single-thread runs on scale_free_ba_16k, pinned
to one P-core (CPU 2), several binaries interleaved, medians, relative to the first binary.

usage: perf_counters.py <bin>... <runs>
Needs kernel.perf_event_paranoid <= 1 (sudo sysctl kernel.perf_event_paranoid=1). Single-thread pinned counts are
reproducible; 8-thread timings differ by 1-6% from code layout alone, so equal instructions with different cycles
point to layout, not to more work.
"""
import os, statistics, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refactor_check as rc
bins = [os.path.abspath(b) for b in sys.argv[1:-1]]; runs = int(sys.argv[-1])
EV = "instructions:u,cycles:u,branch-misses:u"
res = {b: [] for b in bins}
for i in range(runs):
    for b in (bins[i % len(bins):] + bins[:i % len(bins)]):
        part = os.path.join(rc.OUT, "ps1.part"); csv = os.path.join(rc.OUT, "ps1.csv")
        cmd = ["systemd-run", "--user", "--scope", "--quiet", "-p", "MemoryMax=30G", "-p", "MemorySwapMax=0", "timeout", "900",
               "taskset", "-c", "2", "perf", "stat", "-x,", "-o", csv, "-e", EV, b,
               "--graph", os.path.join(rc.REPO, "scale_free_ba_16k.graph"), "--topology", os.path.join(rc.TOPO, "square_40x40.graph"),
               "--mapping", part, "--threads", "1", "--seed", "0", *rc.w.TUNED_ARGS]
        subprocess.run(cmd, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        d = {}
        for line in open(csv):
            f = line.strip().split(",")
            if len(f) > 3 and f[0] and f[0][0].isdigit() and "core" in f[2]: d[f[2]] = float(f[0])
        res[b].append(d)
for k in res[bins[0]][0]:
    base = statistics.median(r[k] for r in res[bins[0]])
    print(f"{k:24s} " + "  ".join(f"{os.path.basename(b)} {statistics.median(r[k] for r in res[b]):.5g} ({statistics.median(r[k] for r in res[b]) / base:.4f})" for b in bins))
