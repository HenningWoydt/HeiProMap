#!/usr/bin/env python3
"""Benchmark Waver-HeiProMap on the 3 smallest full-wafer (750x1150) NASA graphs.

Graphs:
  - dpw8-crm-wb-jig-l1  (n = 17,657,748, m = 44,895,462)
  - dpw8-crm-wbt-jig-l1 (n = 21,604,220, m = 54,760,004)
  - crmhl-level-a       (n = 21,868,681, m = 54,441,692)

Measurements per (graph, thread count) run (default: 8 threads):
  - Mapping runtime: solver_time_s, wall_time_s
  - Mapping memory: peak_rss_kb, peak_rss_gb (via /usr/bin/time -v)
  - Breakdown timings (ms): all solver phases (phases_ms) and all refiners (refiners_ms)
  - Mapping quality metrics: message_count, halo_transfers, hop_count, hop_volume,
    total_message_cost, max_link_load, max_pe_endpoint_load, resource_lb
  - Schedule evaluation (via Waver-Schedule): makespan_cycles, sched_messages,
    sched_max_engine_load, sched_max_link_load, schedule_time_s

Scalability comparison (only with --threads-list of 2+ counts, e.g. 1,8):
  - Speedup (T_1 / T_N) and parallel efficiency ((Speedup / N) * 100%) for total
    mapping time, every solver phase, and every refiner.
"""

import argparse
import csv
import json
import os
import itertools
import re
import signal
import subprocess
import sys
import tempfile
import time

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
HEIPROMAP_ROOT = os.path.dirname(SCRIPT_DIR)
DEFAULT_WAVER_BIN = os.path.join(HEIPROMAP_ROOT, "build", "Waver-HeiProMap")
DEFAULT_SCHED_BIN = os.path.join(HEIPROMAP_ROOT, "build", "Waver-Schedule")
DEFAULT_TOPOLOGY = "/home/henning/Projects/wse-spmv/heipromap_experiments/data/topologies/wafer_full_750x1150.graph"
DEFAULT_COSTS = "/home/henning/Projects/wse-spmv/costs.json"
DEFAULT_MEMORY_MAX = "100G"
DEFAULT_TIMEOUT_S = 1200


_SCOPE_IDS = itertools.count()


def guarded(cmd: list[str], memory_max: str, timeout_s: int, unit: str) -> list[str]:
    """Wrap cmd in a named cgroup scope with a memory cap and a hard timeout; time -v sits outside timeout so RSS covers the child."""
    return ["systemd-run", "--user", "--scope", "--quiet", f"--unit={unit}",
            "-p", f"MemoryMax={memory_max}", "-p", "MemorySwapMax=0",
            "/usr/bin/time", "-v", "timeout", "-k", "30", str(timeout_s), *cmd]


def run_guarded(cmd: list[str], memory_max: str, timeout_s: int) -> tuple[str, str]:
    """Run a guarded command; return (status, output). Status is ok, timeout, killed (e.g. OOM) or exit_<rc>."""
    unit = f"waver-bench-{os.getpid()}-{next(_SCOPE_IDS)}"
    try:
        proc = subprocess.run(guarded(cmd, memory_max, timeout_s, unit), stdout=subprocess.PIPE,
                              stderr=subprocess.STDOUT, text=True, timeout=timeout_s + 120)
    except BaseException as e:
        # Killing the direct child (time -v) would orphan timeout and the solver: stop the whole scope instead.
        subprocess.run(["systemctl", "--user", "stop", f"{unit}.scope"], stdout=subprocess.DEVNULL,
                       stderr=subprocess.DEVNULL)
        if isinstance(e, subprocess.TimeoutExpired):
            return "timeout", e.stdout or ""
        raise
    m = re.search(r"Command (?:exited with non-zero status|terminated by signal) (\d+)", proc.stdout)
    inner = int(m.group(1)) if m else proc.returncode
    if inner == 0 and proc.returncode == 0:
        return "ok", proc.stdout
    if inner == 124:
        return "timeout", proc.stdout
    # cgroup OOM: systemd stops the whole scope, so time -v itself dies by signal (negative returncode).
    if inner in (9, 137) or proc.returncode < 0 or proc.returncode == 137:
        return "killed", proc.stdout
    return f"exit_{inner or proc.returncode}", proc.stdout

DEFAULT_GRAPHS = [
    ("dpw8-crm-wb-jig-l1", "/home/henning/Projects/GraphRepo/graphs/dpw8-crm-wb-jig-l1.graph"),
    ("dpw8-crm-wbt-jig-l1", "/home/henning/Projects/GraphRepo/graphs/dpw8-crm-wbt-jig-l1.graph"),
    ("crmhl-level-a", "/home/henning/Projects/GraphRepo/graphs/crmhl-level-a.graph"),
]

TUNED_ARGS = [
    "--imbalance", "0.03",
    "--config", "fast",
    "--alpha-send", "116",
    "--alpha-recv", "111",
    "--alpha-link", "2",
    "--beta-send", "0",
    "--beta-recv", "8.0",
    "--beta-link", "1.16",
    "--mode", "multilevel",
    "--split-refine-passes", "2",
    "--scatter-refinement", "1",
    "--scatter-finest-topology", "1",
    "--scatter-post-chain-only", "1",
    "--chain-rounds", "1",
    "--chain-finest-topology", "1",
    "--smooth-rounds", "2",
    "--smooth-hop-weight", "2.2",
    "--busy-refinement", "1",
    "--busy-rounds", "2",
    "--busy-top", "0.05",
    "--busy-exact", "1",
    "--corner-rounds", "2",
    "--corner-pair", "0",
    "--corner-top", "0.05",
    "--shift-refinement", "1",
    "--shift-rounds", "1",
    "--shift-messages", "20",
    "--crowd-refinement", "1",
    "--crowd-rounds", "1",
    "--crowd-top", "0.05",
    "--swap-radius", "1",
    "--swap-extended-neighborhood", "1",
]


def parse_waver_output(text: str) -> dict:
    """Extract mapping metrics, peak RSS, and phase/refiner timings from Waver-HeiProMap output."""
    metrics = {}
    phases_ms = {}
    refiners_ms = {}

    int_patterns = {
        "nodes": r"^#Nodes\s*:\s*(\d+)",
        "edges": r"^#Edges\s*:\s*(\d+)",
        "k": r"^k\s*:\s*(\d+)",
        "message_count": r"^Message count \(\|E_pi\|\)\s*:\s*(\d+)",
        "halo_transfers": r"^Halo transfers \(sum S\)\s*:\s*(\d+)",
        "hop_count": r"^Hop count \(sum h\)\s*:\s*(\d+)",
        "hop_volume": r"^Hop volume \(sum h\*S\)\s*:\s*(\d+)",
        "total_message_cost": r"^Total message cost\s*:\s*(\d+)",
        "max_link_load": r"^Max link load\s*:\s*(\d+)",
        "max_pe_endpoint_load": r"^Max PE endpoint load\s*:\s*(\d+)",
        "resource_lb": r"^Resource LB \(max of the two\)\s*:\s*(\d+)",
    }

    in_time_block = False
    for line in text.splitlines():
        m_rss = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", line)
        if m_rss:
            metrics["peak_rss_kb"] = int(m_rss.group(1))
            metrics["peak_rss_gb"] = round(int(m_rss.group(1)) / (1024.0 * 1024.0), 3)
            continue

        m_tot = re.match(r"^Total time \(s\)\s*:\s*([0-9.]+)", line)
        if m_tot:
            metrics["solver_time_s"] = float(m_tot.group(1))
            continue

        for key, pat in int_patterns.items():
            m = re.match(pat, line)
            if m:
                metrics[key] = int(m.group(1))
                break

        if line.strip() == "------- Time (ms) -------":
            in_time_block = True
            continue
        if in_time_block:
            if line.startswith("-------") or not line.strip():
                in_time_block = False
                continue
            m_t = re.match(r"^(\s*)([^:]+?)\s*:\s*([0-9.]+)\s*$", line)
            if m_t:
                indent, label, val = m_t.group(1), m_t.group(2).strip(), float(m_t.group(3))
                if indent:
                    refiners_ms[label] = val
                else:
                    phases_ms[label] = val

    metrics["phases_ms"] = phases_ms
    metrics["refiners_ms"] = refiners_ms
    return metrics


def parse_schedule_output(text: str) -> dict:
    """Extract makespan and scheduler load metrics from Waver-Schedule output."""
    out = {}
    for key, pat in {
        "makespan_cycles": r"^makespan\s+(\d+)",
        "sched_messages": r"^messages\s+(\d+)",
        "sched_max_engine_load": r"^max engine load\s+(\d+)",
        "sched_max_link_load": r"^max link load\s+(\d+)",
    }.items():
        m = re.search(pat, text, re.MULTILINE)
        if m:
            out[key] = int(m.group(1))
    return out


def run_one(waver_bin: str, sched_bin: str, graph_name: str, graph_path: str,
            topology_path: str, costs_path: str, threads: int, tmp_dir: str,
            memory_max: str = DEFAULT_MEMORY_MAX, timeout_s: int = DEFAULT_TIMEOUT_S, seed: int = 0) -> dict:
    """Run Waver-HeiProMap + Waver-Schedule for one (graph, threads) pair."""
    part_path = os.path.join(tmp_dir, f"{graph_name}_t{threads}_s{seed}.part")
    cmd = [
        waver_bin,
        "--graph", graph_path,
        "--topology", topology_path,
        "--mapping", part_path,
        "--threads", str(threads),
        "--seed", str(seed),
        *TUNED_ARGS,
    ]
    t0 = time.monotonic()
    status, out = run_guarded(cmd, memory_max, timeout_s)
    wall_s = time.monotonic() - t0

    res = parse_waver_output(out)
    res["graph"] = graph_name
    res["threads"] = threads
    res["seed"] = seed
    res["status"] = status
    res["wall_time_s"] = round(wall_s, 3)
    if status != "ok":
        print(f"  FAILED ({status}); last output:\n" + "\n".join(out.splitlines()[-5:]), flush=True)

    if status == "ok" and os.path.exists(sched_bin) and os.path.exists(part_path):
        sched_cmd = [
            sched_bin,
            "--graph", graph_path,
            "--topology", topology_path,
            "--mapping", part_path,
            "--schedule-seed", "0",
        ]
        if os.path.exists(costs_path):
            sched_cmd.extend(["--costs", costs_path])
        s_t0 = time.monotonic()
        s_status, s_out = run_guarded(sched_cmd, memory_max, timeout_s)
        res["schedule_time_s"] = round(time.monotonic() - s_t0, 3)
        res["sched_status"] = s_status
        res.update(parse_schedule_output(s_out))

    if os.path.exists(part_path):
        os.remove(part_path)
    return res


def aggregate_seeds(runs: list[dict]) -> dict:
    """Mean of every numeric metric (and of phases_ms/refiners_ms) over the seeds that ran ok; per-seed results kept under 'seeds'."""
    ok = [r for r in runs if r["status"] == "ok"]
    failed = [r["status"] for r in runs if r["status"] != "ok"]
    agg = {"graph": runs[0]["graph"], "threads": runs[0]["threads"], "status": failed[0] if failed else "ok",
           "n_ok": len(ok), "seeds": runs}
    pool = ok or runs  # wall_time_s exists even for failed runs
    mean = lambda vals: round(sum(vals) / len(vals), 3)
    for key in {k for r in pool for k, v in r.items() if isinstance(v, (int, float)) and not isinstance(v, bool)}:
        if key in ("threads", "seed"):
            continue
        vals = [r[key] for r in pool if key in r]
        agg[key] = mean(vals)
    for block in ("phases_ms", "refiners_ms"):
        names = {n for r in pool for n in r.get(block, {})}
        agg[block] = {n: mean([r[block][n] for r in pool if n in r.get(block, {})]) for n in names}
    sched = [r.get("sched_status") for r in ok if "sched_status" in r]
    if sched:
        agg["sched_status"] = next((st for st in sched if st != "ok"), "ok")
    return agg


def compute_scaling(r1: dict, r8: dict) -> dict:
    """Compute speedup and parallel efficiency between 1-thread and N-thread runs."""
    t_par = r8["threads"]
    t1 = r1.get("solver_time_s") or r1["wall_time_s"]
    t8 = r8.get("solver_time_s") or r8["wall_time_s"]
    speedup = t1 / t8 if t8 > 0 else 0.0
    efficiency = (speedup / t_par) * 100.0

    refiner_scaling = {}
    for name, ms1 in r1.get("refiners_ms", {}).items():
        ms8 = r8.get("refiners_ms", {}).get(name, 0.0)
        if ms1 > 0 and ms8 > 0:
            sp = ms1 / ms8
            refiner_scaling[name] = {
                "t1_ms": ms1,
                "tN_ms": ms8,
                "speedup": round(sp, 2),
                "efficiency_pct": round((sp / t_par) * 100.0, 1),
            }

    phase_scaling = {}
    for name, ms1 in r1.get("phases_ms", {}).items():
        ms8 = r8.get("phases_ms", {}).get(name, 0.0)
        if ms1 > 0 and ms8 > 0:
            sp = ms1 / ms8
            phase_scaling[name] = {
                "t1_ms": ms1,
                "tN_ms": ms8,
                "speedup": round(sp, 2),
                "efficiency_pct": round((sp / t_par) * 100.0, 1),
            }

    return {
        "t1_s": t1,
        "tN_s": t8,
        "speedup": round(speedup, 2),
        "efficiency_pct": round(efficiency, 1),
        "phases": phase_scaling,
        "refiners": refiner_scaling,
    }


CSV_METRICS = [
    "status", "sched_status", "solver_time_s", "wall_time_s", "peak_rss_gb", "message_count", "halo_transfers",
    "hop_count", "hop_volume", "total_message_cost", "max_link_load", "max_pe_endpoint_load", "resource_lb",
    "makespan_cycles", "sched_messages", "sched_max_engine_load", "sched_max_link_load", "schedule_time_s",
]


def write_csv(results: dict, path: str) -> None:
    """One row per (graph, threads, seed) plus a 'mean' row per (graph, threads); phase/refiner timings as extra columns."""
    rows = []
    for gname, by_t in results["runs"].items():
        for t, agg in by_t.items():
            for r in agg["seeds"]:
                rows.append((gname, t, str(r["seed"]), "", r))
            rows.append((gname, t, "mean", f"{agg['n_ok']}/{len(agg['seeds'])}", agg))
    phase_cols = sorted({n for *_, r in rows for n in r.get("phases_ms", {})})
    refiner_cols = sorted({n for *_, r in rows for n in r.get("refiners_ms", {})})
    with open(path, "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["graph", "threads", "seed", "n_ok", *CSV_METRICS,
                     *[f"phase_ms:{n}" for n in phase_cols], *[f"refiner_ms:{n}" for n in refiner_cols]])
        for gname, t, seed, n_ok, r in rows:
            wr.writerow([gname, t, seed, n_ok, *[r.get(k, "") for k in CSV_METRICS],
                         *[r.get("phases_ms", {}).get(n, "") for n in phase_cols],
                         *[r.get("refiners_ms", {}).get(n, "") for n in refiner_cols]])


def save_results(results: dict, json_path: str, csv_path: str) -> None:
    """Write JSON and CSV (each via a temp file + rename, so a kill mid-write never leaves a truncated file)."""
    with open(json_path + ".tmp", "w") as f:
        json.dump(results, f, indent=2)
    os.replace(json_path + ".tmp", json_path)
    write_csv(results, csv_path + ".tmp")
    os.replace(csv_path + ".tmp", csv_path)


def print_summary(results: dict, threads_list: list[int]) -> None:
    """Print human-readable benchmark and scalability tables."""
    print("\n" + "=" * 100)
    print("WAVER BENCHMARK SUMMARY (750x1150 Full Wafer)")
    print("=" * 100)
    hdr = f"{'Graph':<22} | {'T':>2} | {'Status':<12} | {'Map(s)':>8} | {'RSS(GB)':>7} | {'Makespan':>8} | {'HopVol':>12} | {'MaxLink':>7} | {'MaxEng':>7}"
    print(hdr)
    print("-" * len(hdr))
    for gname, by_t in results["runs"].items():
        for t in threads_list:
            r = by_t[str(t)]
            status = f"{r.get('status', '?')} {r.get('n_ok', '?')}/{len(r.get('seeds', [])) or '?'}"
            print(
                f"{gname:<22} | {t:>2} | {status:<12} | {r.get('solver_time_s', r['wall_time_s']):>8.2f} | "
                f"{r.get('peak_rss_gb', 0.0):>7.2f} | {r.get('makespan_cycles', -1):>8} | "
                f"{r.get('hop_volume', -1):>12} | {r.get('sched_max_link_load', r.get('max_link_load', -1)):>7} | "
                f"{r.get('sched_max_engine_load', r.get('max_pe_endpoint_load', -1)):>7}"
            )

    if results["scaling"]:
        print("\n" + "=" * 100)
        print(f"SCALABILITY ({threads_list[0]} thread vs {threads_list[-1]} threads)")
        print("=" * 100)
        for gname, sc in results["scaling"].items():
            print(f"\n[{gname}] Total: {sc['t1_s']:.2f}s -> {sc['tN_s']:.2f}s | Speedup: {sc['speedup']:.2f}x | Efficiency: {sc['efficiency_pct']:.1f}%")
            print(f"  {'Refiner':<22} | {'1T (ms)':>10} | {'NT (ms)':>10} | {'Speedup':>8} | {'Eff(%)':>7}")
            print("  " + "-" * 66)
            for rname, rs in sorted(sc["refiners"].items(), key=lambda kv: -kv[1]["t1_ms"]):
                print(f"  {rname:<22} | {rs['t1_ms']:>10.1f} | {rs['tN_ms']:>10.1f} | {rs['speedup']:>7.2f}x | {rs['efficiency_pct']:>6.1f}%")


def main() -> int:
    parser = argparse.ArgumentParser(description="Benchmark Waver-HeiProMap on the 3 smallest full-wafer graphs.")
    parser.add_argument("--waver-bin", default=DEFAULT_WAVER_BIN)
    parser.add_argument("--sched-bin", default=DEFAULT_SCHED_BIN)
    parser.add_argument("--topology", default=DEFAULT_TOPOLOGY)
    parser.add_argument("--costs", default=DEFAULT_COSTS)
    parser.add_argument("--memory-max", default=DEFAULT_MEMORY_MAX, help="cgroup MemoryMax per run (default: 100G)")
    parser.add_argument("--timeout", type=int, default=DEFAULT_TIMEOUT_S, help="Timeout per run in seconds (default: 1200)")
    parser.add_argument("--seeds", default="0,1", help="Comma-separated seeds; metrics are averaged (default: 0,1)")
    parser.add_argument("--threads-list", default="8", help="Comma-separated thread counts; with 2+ the first and last are compared for scalability (default: 8)")
    parser.add_argument("--out", default=os.path.join(SCRIPT_DIR, "waver_benchmark_results.json"))
    parser.add_argument("--csv", default=None, help="CSV output path (default: --out with .csv extension)")
    args = parser.parse_args()
    # Turn SIGTERM/SIGHUP into SystemExit so run_guarded can stop the running scope before the script exits.
    for sig in (signal.SIGTERM, signal.SIGHUP):
        signal.signal(sig, lambda signum, _frame: sys.exit(128 + signum))

    threads_list = [int(x.strip()) for x in args.threads_list.split(",") if x.strip()]
    seeds = [int(x.strip()) for x in args.seeds.split(",") if x.strip()]
    results = {"topology": args.topology, "threads_list": threads_list, "seeds": seeds, "complete": False,
               "runs": {}, "scaling": {}}
    csv_path = args.csv or os.path.splitext(args.out)[0] + ".csv"

    with tempfile.TemporaryDirectory(prefix="waver_bench_") as tmp_dir:
        for gname, gpath in DEFAULT_GRAPHS:
            results["runs"][gname] = {}
            for t in threads_list:
                print(f"Running {gname} with {t} thread(s)...", flush=True)
                per_seed = []
                for seed in seeds:
                    print(f"  seed {seed}", flush=True)
                    per_seed.append(run_one(
                        args.waver_bin, args.sched_bin, gname, gpath, args.topology, args.costs, t, tmp_dir,
                        args.memory_max, args.timeout, seed,
                    ))
                    # Save after every run so finished runs survive an abort ("complete": false until the end).
                    results["runs"][gname][str(t)] = aggregate_seeds(per_seed)
                    save_results(results, args.out, csv_path)
            first, last = results["runs"][gname][str(threads_list[0])], results["runs"][gname][str(threads_list[-1])]
            if len(threads_list) >= 2 and first["status"] == "ok" and last["status"] == "ok":
                results["scaling"][gname] = compute_scaling(
                    results["runs"][gname][str(threads_list[0])],
                    results["runs"][gname][str(threads_list[-1])],
                )

    results["complete"] = True
    save_results(results, args.out, csv_path)
    print_summary(results, threads_list)
    print(f"\nSaved JSON results to {args.out}")
    print(f"Saved CSV results to {csv_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
