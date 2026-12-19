#!/usr/bin/env python3
"""Phase times of chain refinement on scale_free_ba_16k (8 threads), several binaries interleaved, medians.

usage: chain_phases.py <bin>... <runs>
Phase 1 includes the quotient build; phase 2 includes the retry.
"""
import os, re, statistics, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refactor_check as rc
bins = [os.path.abspath(b) for b in sys.argv[1:-1]]; runs = int(sys.argv[-1])
name, graph, topo, thr = [c for c in rc.CASES if c[0] == "scale_free_ba_16k_8T"][0]
res = {b: [] for b in bins}
for i in range(runs):
    for b in (bins[i % len(bins):] + bins[:i % len(bins)]):
        part = os.path.join(rc.OUT, "ph.part")
        cmd = ["systemd-run", "--user", "--scope", "--quiet", "-p", "MemoryMax=30G", "-p", "MemorySwapMax=0", "timeout", "900", b,
               "--graph", os.path.join(rc.REPO, graph + ".graph"), "--topology", os.path.join(rc.TOPO, topo + ".graph"),
               "--mapping", part, "--threads", str(thr), "--seed", "0", *rc.w.TUNED_ARGS, "--chain-verbose", "1"]
        out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
        rows = re.findall(r"\[chain-time\] build ([0-9.e+-]+)s, phase1 ([0-9.e+-]+)s, phase2 ([0-9.e+-]+)s", out)
        res[b].append((sum(float(r[1]) for r in rows) * 1000, sum(float(r[2]) for r in rows) * 1000, len(rows)))
for b in bins:
    p1 = statistics.median(r[0] for r in res[b]); p2 = statistics.median(r[1] for r in res[b])
    print(f"{os.path.basename(b):12s} rounds {res[b][0][2]}  phase1(+build) {p1:.0f} ms  phase2(+retry) {p2:.0f} ms")
