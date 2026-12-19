#!/usr/bin/env python3
"""Refactor regression check: refactor_check.py --save|--check [ref.json]

Each case runs build/Waver-HeiProMap (or $WAVER_BIN) with the benchmark flags (tools/waver_benchmark.TUNED_ARGS),
seed 0 and --trace-hash 1, and compares the quality metrics and a sha256 of all [trace] lines with the reference
refactor_ref.json next to this script. The traces are kept as build/refactor/rc_ref_<case>.trace and
rc_cur_<case>.trace (first_diff.py finds the first differing line). Release builds use -Ofast: moving floating-point
code into a helper can change the result; force-inline such helpers (see waver_chain_refinement.h).
"""
import hashlib, json, os, subprocess, sys

D = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(D))
OUT = os.path.join(ROOT, "build", "refactor")  # traces and temporary files (git-ignored)
os.makedirs(OUT, exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, "tools"))
import waver_benchmark as w  # noqa: E402

BIN = os.environ.get("WAVER_BIN", os.path.join(ROOT, "build", "Waver-HeiProMap"))
REPO = "/home/henning/Projects/GraphRepo/graphs"
TOPO = "/home/henning/Projects/wse-spmv/heipromap_experiments/data/topologies"
KEYS = ["message_count", "hop_volume", "total_message_cost", "max_link_load", "max_pe_endpoint_load"]

# (name, graph, topology, threads)
CASES = [
    ("NACA0015_8T", "NACA0015", "wafer_75x115", 8),
    ("NACA0015_1T", "NACA0015", "wafer_75x115", 1),
    ("scale_free_ba_16k_8T", "scale_free_ba_16k", "square_40x40", 8),
    ("mesh2d_16k_8T", "mesh2d_16k", "square_40x40", 8),
]


def run_case(name, graph, topo, threads, extra=()):
    part = os.path.join(OUT, f"rc_{name}.part")
    cmd = ["systemd-run", "--user", "--scope", "--quiet", "-p", "MemoryMax=30G", "-p", "MemorySwapMax=0",
           "timeout", "900", BIN,
           "--graph", os.path.join(REPO, graph + ".graph"),
           "--topology", os.path.join(TOPO, topo + ".graph"),
           "--mapping", part, "--threads", str(threads), "--seed", "0", "--trace-hash", "1", *w.TUNED_ARGS, *extra]
    p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if os.path.exists(part):
        os.remove(part)
    trace = [l for l in p.stdout.splitlines() if l.startswith("[trace]")]
    m = w.parse_waver_output(p.stdout)
    return {
        "status": "ok" if p.returncode == 0 else f"exit {p.returncode}",
        "metrics": {k: m.get(k) for k in KEYS},
        "trace_lines": len(trace),
        "trace_sha": hashlib.sha256("\n".join(trace).encode()).hexdigest()[:16],
        "solver_time_s": m.get("solver_time_s"),
    }, trace


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "--check"
    ref_path = sys.argv[2] if len(sys.argv) > 2 else os.path.join(D, "refactor_ref.json")
    if mode not in ("--save", "--check"):
        sys.exit(__doc__)
    ref = json.load(open(ref_path)) if mode == "--check" else {}
    out, n_bad = {}, 0
    for case in CASES:
        name = case[0]
        r, trace = run_case(*case)
        out[name] = r
        cost = r["metrics"]["total_message_cost"]
        if mode == "--save":
            open(os.path.join(OUT, f"rc_ref_{name}.trace"), "w").write("\n".join(trace) + "\n")
            print(f"SAVED {name:22s} cost {cost}  trace {r['trace_sha']} ({r['trace_lines']} lines)  {r['solver_time_s']}s")
            if r["status"] != "ok":
                print(f"      status {r['status']}")
                n_bad += 1
            continue
        open(os.path.join(OUT, f"rc_cur_{name}.trace"), "w").write("\n".join(trace) + "\n")
        rr = ref.get(name)
        same = rr is not None and r["status"] == "ok" and r["metrics"] == rr["metrics"] and r["trace_sha"] == rr["trace_sha"]
        dt = r["solver_time_s"] - rr["solver_time_s"] if rr and r["solver_time_s"] and rr["solver_time_s"] else 0.0
        ref_t = rr["solver_time_s"] if rr else None
        print(f"{'SAME' if same else 'DIFF'}  {name:22s} cost {cost}  trace {r['trace_sha']}  time {r['solver_time_s']}s "
              f"(ref {ref_t}s, {dt:+.3f}s)")
        if not same:
            n_bad += 1
            print(f"      metrics now {r['metrics']}")
            if rr:
                print(f"      metrics ref {rr['metrics']}")
            print(f"      first diff: python3 {os.path.join(D, 'first_diff.py')} {os.path.join(OUT, f'rc_ref_{name}.trace')} "
                  f"{os.path.join(OUT, f'rc_cur_{name}.trace')}")
    if mode == "--save":
        json.dump(out, open(ref_path, "w"), indent=1)
        print(f"==> reference written to {ref_path}")
    else:
        print("==> ALL IDENTICAL" if n_bad == 0 else f"==> {n_bad} case(s) differ or failed")
    sys.exit(1 if n_bad else 0)


if __name__ == "__main__":
    main()
