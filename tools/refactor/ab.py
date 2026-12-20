#!/usr/bin/env python3
"""A/B timing of two binaries, alternating runs, medians.

usage: ab.py <total|message|chain|profile:<Name>> <bin_a> <bin_b> [runs] [case names...]
  total:   solver time of the whole run
  profile:<Name>: time of the profiler entry [F] or [K] <Name>, e.g. profile:WaverScatterRefinement
  message: summed time of the message refinement (--message-verbose 1)
  chain:   summed time of the chain refinement (--chain-verbose 1)
"""
import os, re, statistics, subprocess, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import refactor_check as rc  # noqa: E402

mode, a, b = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3])
runs = int(sys.argv[4]) if len(sys.argv) > 4 else 5
names = sys.argv[5:] or ["NACA0015_1T", "scale_free_ba_16k_8T"]
cases = [c for c in rc.CASES if c[0] in names]
extra = [] if mode.startswith("profile:") else {"total": [], "message": ["--message-verbose", "1"], "chain": ["--chain-verbose", "1"]}[mode]


def run(binp, name, graph, topo, threads):
    part = os.path.join(rc.OUT, f"ab_{name}.part")
    cmd = ["systemd-run", "--user", "--scope", "--quiet", "-p", "MemoryMax=30G", "-p", "MemorySwapMax=0",
           "timeout", "900", binp, "--graph", os.path.join(rc.REPO, graph + ".graph"),
           "--topology", os.path.join(rc.TOPO, topo + ".graph"), "--mapping", part, "--threads", str(threads),
           "--seed", "0", *rc.w.TUNED_ARGS, *extra]
    out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True).stdout
    if os.path.exists(part):
        os.remove(part)
    if mode.startswith("profile:"):
        plain = re.sub(r"\x1b\[[0-9;]*m", "", out)
        ms = [float(x) for x in re.findall(r"\[[FK]\] " + re.escape(mode[8:]) + r"\s+(?:-|\d+)\s+([0-9.]+)", plain)]
        return sum(ms), len(ms)
    if mode == "total":
        return rc.w.parse_waver_output(out).get("solver_time_s") * 1000, 1
    if mode == "message":
        ms = [float(x) for x in re.findall(r"\[message\] iter \d+: total ([0-9.e+-]+) ms", out)]
        return sum(ms), len(ms)
    rows = re.findall(r"\[chain-time\] build ([0-9.e+-]+)s, phase1 ([0-9.e+-]+)s, phase2 ([0-9.e+-]+)s", out)
    return sum(1000 * (float(x) + float(y) + float(z)) for x, y, z in rows), len(rows)


t = {(c[0], x): [] for c in cases for x in "ab"}
for i in range(runs):
    for c in cases:
        for x, binp in (("a", a), ("b", b)) if i % 2 == 0 else (("b", b), ("a", a)):
            t[(c[0], x)].append(run(binp, *c))
for c in cases:
    A, B = t[(c[0], "a")], t[(c[0], "b")]
    ma, mb = statistics.median(r[0] for r in A), statistics.median(r[0] for r in B)
    print(f"{c[0]:22s} {mode} ({A[0][1]}/{B[0][1]} parts) a {ma:.0f} ms {sorted(round(r[0]) for r in A)}  "
          f"b {mb:.0f} ms {sorted(round(r[0]) for r in B)}  b/a {mb / ma:.3f}")
