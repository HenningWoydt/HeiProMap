#!/usr/bin/env python3
"""Benchmark HeiProMap against IntegratedMapping, SharedMap and Mt-KaHyPar.

Every run is a separate systemd scope with a hard memory cap and no swap (a run that hits the cap is reported as
OOM instead of pushing the machine into swap) and a wall-clock timeout. All mappings are scored by the same
processmappinganalyzer (communication cost = QAP, balance), so the numbers do not depend on the tool's own output.

Results are appended to a CSV (one line per run) and a table is printed at the end.
"""
import argparse
import csv
import json
import os
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
P = Path.home() / "Projects"
HEIPROMAP = ROOT / "build" / "HeiProMap"
SHAREDMAP = P / "HeiProMap-Experiments/software/SharedMap-1.1.0/SharedMap/build/SharedMap"
INTMAP_DIR = P / "ProMapRepo2/software/IntegratedMapping/IntegratedProcessMapping/deploy"
MTKAHYPAR_DIR = P / "ProMapRepo/software/Mt-KaHyPar-1.6.1/mt-kahypar/build"
MTKAHYPAR = MTKAHYPAR_DIR / "mt-kahypar/application/MtKaHyPar"
TARGET_GEN = MTKAHYPAR_DIR / "tools/HierarchicalTargetGraphGenerator"
ANALYZER = P / "HeiProMap-Experiments/software/Analyzer/ProcessMappingAnalyzer/build/processmappinganalyzer"
GRAPH_DIR = P / "GraphRepo/graphs"

# profile -> (HeiProMap, SharedMap, IntMap, Mt-KaHyPar preset)
PROFILES = {
    "fast": ("fast", "fast", "fastmap", "default"),
    "eco": ("eco", "eco", "ecomap", None),
    "strong": ("strong", "strong", "strongmap", "quality"),
}


def prod(hierarchy):
    k = 1
    for x in hierarchy.split(":"):
        k *= int(x)
    return k


def commands(tool, profile, graph, hierarchy, distance, imb, seed, threads, out, tmp, target):
    hp, sm, im, mt = PROFILES[profile]
    if tool == "HeiProMap":
        return [str(HEIPROMAP), "--graph", graph, "--mapping", out, "--hierarchy", hierarchy, "--distance", distance,
                "--imbalance", str(imb), "--config", hp, "--seed", str(seed), "--simple-refinement", "true",
                "--threads", str(threads)]
    if tool == "SharedMap":
        return [str(SHAREDMAP), "-g", graph, "-m", out, "-h", hierarchy, "-d", distance, "-e", str(imb),
                "--config", sm, "--strategy", "nb_layer", "--seed", str(seed), "-t", str(threads)]
    if tool == "IntMap":
        if threads != 1:
            return None  # sequential
        return [str(INTMAP_DIR / im), graph, f"--seed={seed}", f"--k={prod(hierarchy)}", f"--imbalance={imb * 100:g}",
                f"--hierarchy_parameter_string={hierarchy}", f"--distance_parameter_string={distance}",
                f"--output_filename={out}"]
    if tool == "Mt-KaHyPar":
        if mt is None:
            return None
        return [str(MTKAHYPAR), "-h", graph, "-g", target, "-k", str(prod(hierarchy)), "-e", str(imb),
                "--preset-type", mt, "--seed", str(seed), "-t", str(threads), "--file-format", "metis",
                "-o", "steiner_tree", "-w", "--partition-output-folder", tmp]
    raise ValueError(tool)


def target_graph(hierarchy, distance):
    """Mt-KaHyPar needs the machine as a target graph; generated once per hierarchy."""
    d = ROOT / "data" / "mtkahypar_targets"
    d.mkdir(parents=True, exist_ok=True)
    path = d / f"target_{hierarchy.replace(':', '-')}_{distance.replace(':', '-')}.graph"
    if not path.exists():
        with tempfile.TemporaryDirectory() as t:
            subprocess.run([str(TARGET_GEN), "--out-folder", t, "--hierarchy", hierarchy,
                            "--communication-costs", distance, "--filename-prefix", "target"], check=True,
                           stdout=subprocess.DEVNULL)
            made = sorted(Path(t).rglob("*.graph"))
            if not made:
                sys.exit("target graph generator produced no file")
            shutil.move(str(made[0]), path)
    return str(path)


def run_one(cmd, cap_gb, timeout, env_extra=None):
    """Runs cmd in a memory-capped scope; returns (status, wall seconds, peak MB)."""
    tfile = tempfile.NamedTemporaryFile(delete=False)
    tfile.close()
    wrapped = ["systemd-run", "--user", "--scope", "--quiet", "--collect", "-p", f"MemoryMax={cap_gb}G",
               "-p", "MemorySwapMax=0", "--", "/usr/bin/time", "-f", "%M", "-o", tfile.name, "timeout", "-s", "KILL",
               str(timeout)] + cmd
    env = dict(os.environ, **(env_extra or {}))
    t0 = time.monotonic()
    p = subprocess.run(wrapped, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    wall = time.monotonic() - t0
    try:
        peak = float(Path(tfile.name).read_text().strip().splitlines()[-1]) / 1024.0
    except (ValueError, IndexError, OSError):
        peak = float("nan")
    os.unlink(tfile.name)
    if p.returncode == 0:
        return "ok", wall, peak
    if wall >= timeout - 1 and p.returncode in (137, -9):
        return "timeout", wall, peak
    if p.returncode in (137, -9, 143, -15):
        return "oom", wall, peak  # killed by the cap (the scope's OOM kill reaches the wrapper as SIGKILL or SIGTERM)
    return f"fail({p.returncode})", wall, peak


def score(graph, mapping, hierarchy, distance, imb):
    out = tempfile.NamedTemporaryFile(suffix=".json", delete=False)
    out.close()
    p = subprocess.run([str(ANALYZER), graph, mapping, hierarchy, distance, str(imb), out.name],
                       capture_output=True, text=True)
    try:
        d = json.loads(Path(out.name).read_text())
    except (ValueError, OSError):
        return None
    finally:
        os.unlink(out.name)
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--graphs", nargs="+", default=["nlpkkt80", "audikw_1"])
    ap.add_argument("--hierarchy", default="24:2:72")
    ap.add_argument("--distance", default="1:2:3")
    ap.add_argument("--imbalance", type=float, default=0.03)
    ap.add_argument("--profiles", nargs="+", default=["fast", "eco", "strong"])
    ap.add_argument("--tools", nargs="+", default=["HeiProMap", "SharedMap", "IntMap", "Mt-KaHyPar"])
    ap.add_argument("--threads", nargs="+", type=int, default=[1, 4])
    ap.add_argument("--seeds", nargs="+", type=int, default=[0])
    ap.add_argument("--mem-gb", type=int, default=15)
    ap.add_argument("--timeout", type=int, default=1800, help="seconds per run")
    ap.add_argument("--csv", default=str(ROOT / "data" / "baseline_bench.csv"))
    a = ap.parse_args()

    for b in (HEIPROMAP, SHAREDMAP, ANALYZER, MTKAHYPAR, TARGET_GEN):
        if not b.exists():
            sys.exit(f"missing binary: {b}")
    target = target_graph(a.hierarchy, a.distance)
    Path(a.csv).parent.mkdir(parents=True, exist_ok=True)
    new = not Path(a.csv).exists()
    f = open(a.csv, "a", newline="")
    w = csv.writer(f)
    if new:
        w.writerow(["graph", "tool", "profile", "threads", "seed", "status", "wall_s", "peak_mb", "qap", "max_balance",
                    "feasible"])
    rows = []
    for g in a.graphs:
        graph = str(GRAPH_DIR / f"{g}.graph")
        for profile in a.profiles:
            for tool in a.tools:
                for threads in a.threads:
                    for seed in a.seeds:
                        with tempfile.TemporaryDirectory() as tmp:
                            out = str(Path(tmp) / "mapping.txt")
                            cmd = commands(tool, profile, graph, a.hierarchy, a.distance, a.imbalance, seed, threads,
                                           out, tmp, target)
                            if cmd is None:
                                continue
                            print(f"{g} {tool} {profile} t={threads} seed={seed} ...", flush=True)
                            status, wall, peak = run_one(cmd, a.mem_gb, a.timeout,
                                                         {"OMP_PROC_BIND": "close", "OMP_PLACES": "cores"})
                            qap = bal = ""
                            feasible = ""
                            if status == "ok":
                                if tool == "Mt-KaHyPar":
                                    parts = sorted(Path(tmp).glob("*.part*"))
                                    if parts:
                                        shutil.move(str(parts[0]), out)
                                res = score(graph, out, a.hierarchy, a.distance, a.imbalance) if Path(out).exists() else None
                                if res is None:
                                    status = "no-output"
                                else:
                                    qap = res.get("comm_cost", "")
                                    bal = res.get("balance", res.get("max_balance", res.get("imbalance", "")))
                                    feasible = res.get("feasible", res.get("balanced", ""))
                            w.writerow([g, tool, profile, threads, seed, status, f"{wall:.2f}", f"{peak:.0f}", qap, bal,
                                        feasible])
                            f.flush()
                            rows.append((g, tool, profile, threads, seed, status, wall, peak, qap, bal, feasible))
                            print(f"   -> {status} {wall:.1f}s peak {peak:.0f} MB QAP {qap} balance {bal}", flush=True)
    f.close()

    print("\n=== Summary (median over seeds) ===")
    print(f"{'Graph':<12} {'Profile':<7} {'Tool':<11} {'T':>2} {'Status':<10} {'Time (s)':>9} {'Peak MB':>8} {'QAP':>14} {'Balance':>8}")
    keyf = lambda r: (r[0], r[2], r[1], r[3])
    groups = {}
    for r in rows:
        groups.setdefault(keyf(r), []).append(r)
    for k in sorted(groups):
        rs = groups[k]
        ok = [r for r in rs if r[5] == "ok"]
        status = "ok" if ok else rs[0][5]
        med = lambda i: statistics.median(float(r[i]) for r in ok) if ok else float("nan")
        qaps = [float(r[8]) for r in ok if r[8] != ""]
        bals = [float(r[9]) for r in ok if r[9] != ""]
        print(f"{k[0]:<12} {k[1]:<7} {k[2]:<11} {k[3]:>2} {status:<10} {med(6):>9.1f} {med(7):>8.0f} "
              f"{(statistics.median(qaps) if qaps else float('nan')):>14.0f} {(statistics.median(bals) if bals else float('nan')):>8.4f}")


if __name__ == "__main__":
    main()
