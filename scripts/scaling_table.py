#!/usr/bin/env python3
"""Rebuild HeiProMap (with profiler), run it with 1/2/4 threads and print a
table: time at 1 thread and parallel efficiency at 2 and 4 threads per profiler row.

efficiency(p) = T1 / (p * Tp)
"""
import argparse
import os
import re
import resource
import shutil
import statistics
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
THREADS = [1, 2, 4]
ANSI = re.compile(r"\x1b\[[0-9;]*m")
ROW = re.compile(r"^(.*?)\s{3}\s*(\S+)\s{3}\s*(\S+)\s{3}\s*(\S+)\s{3}\s*(\S+)\s*$")


def mem_guard(frac):
    total = os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    limit = int(total * frac)

    def f():
        resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
    return f


def parse_profile(text):
    """Return ordered dict: path-key -> total ms."""
    rows = {}  # key -> [depth, label, ms]
    group = func = None
    for line in ANSI.sub("", text).splitlines():
        m = ROW.match(line.rstrip())
        if not m:
            continue
        scope, _calls, total, _avg, _pct = m.groups()
        scope = scope.rstrip()
        try:
            ms = float(total)
        except ValueError:
            continue
        s = scope.strip()
        if s == "TOTAL":
            key, depth, label = "TOTAL", 0, "TOTAL"
        elif "[G]" in s:
            group, func = s.split("[G]", 1)[1].strip(), None
            key, depth, label = group, 1, "+-- [G] " + group
        elif "[F]" in s:
            func = s.split("[F]", 1)[1].strip()
            key, depth, label = f"{group} / {func}", 2, "|   +-- [F] " + func
        elif "[K]" in s:
            k = s.split("[K]", 1)[1].strip()
            key, depth, label = f"{group} / {func} / {k}", 3, "|   |   +-- [K] " + k
        else:
            continue
        if key in rows:
            rows[key][2] += ms
        else:
            rows[key] = [depth, label, ms]
    return rows


def print_table(results, min_ms):
    base = results[1]
    use_color = sys.stdout.isatty() and "NO_COLOR" not in os.environ
    R, B = "\x1b[0m", "\x1b[1m"
    bg = ["\x1b[48;5;236m", "\x1b[48;5;238m"]
    hdr_bg, rule_fg = "\x1b[48;5;24m", "\x1b[38;5;244m"

    def eff_color(e):
        return "\x1b[38;5;78m" if e >= 0.8 else "\x1b[38;5;221m" if e >= 0.5 else "\x1b[38;5;203m"

    nw = 56
    width = nw + 3 + 12 + 3 + 8 + 3 + 8 + 3 + 9
    rule = "-" * width
    out = lambda t: print(rule_fg + t + R if use_color else t)
    out(rule)
    h = f"{'Scope':<{nw}}   {'T1 (ms)':>12}   {'Eff 2T':>8}   {'Eff 4T':>8}   {'Speedup':>9}"
    print(f"{hdr_bg}{B}{h}{R}" if use_color else h)
    out(rule)
    out("Speedup = total 4-thread runtime / runtime if this row ran at 100% efficiency "
        "(T1/4). Nested rows overlap; do not combine.")
    out(rule)
    n = 0
    for key, (depth, label, t1) in base.items():
        if t1 < min_ms and key != "TOTAL":
            continue
        name = label if len(label) <= nw else label[: nw - 1] + "~"
        cells = []
        for t in THREADS[1:]:
            e = results[t].get(key)
            e = t1 / (t * e[2]) if e and e[2] > 0 else None
            txt = f"{e:>8.2f}" if e is not None else f"{'-':>8}"
            cells.append(f"{eff_color(e)}{txt}\x1b[39m" if use_color and e is not None else txt)
        # speedup of the whole run at 4 threads if this row scaled perfectly
        tp, tot = results[4].get(key), results[4]["TOTAL"][2]
        sp = tot / (tot - max(0.0, tp[2] - t1 / 4)) if tp and tot > 0 else None
        gtxt = f"{sp:>8.2f}x" if sp is not None else f"{'-':>9}"
        line = f"{name:<{nw}}   {t1:>12.1f}   {cells[0]}   {cells[1]}   {gtxt}"
        if use_color:
            b = B if depth <= 1 else ""
            line = f"{bg[n % 2]}{b}{line}{R}"
        print(line)
        n += 1
    out(rule)


SUMMARY_KEYS = {
    "Lmax": "lmax", "Final QAP": "qap", "max block w": "max_w",
    "#oload partitions": "n_over", "Sum oload weights": "sum_over",
    "Total solve time": "solve_ms",
}


def parse_summary(text):
    """Final QAP / balance lines of the solver (the last occurrence of each key)."""
    out = {}
    for line in ANSI.sub("", text).splitlines():
        if ":" not in line:
            continue
        name, _, val = line.partition(":")
        key = SUMMARY_KEYS.get(name.strip())
        if key:
            try:
                out[key] = float(val.split()[0])
            except (ValueError, IndexError):
                pass
    m = re.search(r"Total Time in HeiProMap\.cpp \(s\):\s*([0-9.eE+-]+)", text)
    if m:
        out["wall_s"] = float(m.group(1))
    return out


def check_summary(t, rep, sm):
    """Returns a list of error strings for one run."""
    errs = []
    for k in ("lmax", "qap", "max_w"):
        if k not in sm:
            errs.append(f"missing '{k}' in output")
    if errs:
        return errs
    if sm["qap"] <= 0:
        errs.append(f"QAP is {sm['qap']:.0f}")
    if sm["max_w"] > sm["lmax"]:
        errs.append(f"max block w {sm['max_w']:.0f} > Lmax {sm['lmax']:.0f}")
    if sm.get("n_over", 0) > 0:
        errs.append(f"{sm['n_over']:.0f} overloaded blocks")
    return errs


def print_summary(sums):
    print("\nFinal result per run")
    print(f"{'Threads':>7} {'Run':>4} {'QAP':>16} {'max block w':>12} {'Lmax':>10} {'#oload':>7} {'Wall (s)':>9}  Status")
    bad = 0
    for t in [t for t in [0] + THREADS if t in sums]:
        for rep, (sm, errs) in enumerate(sums[t], 1):
            status = "OK" if not errs else "ERROR: " + "; ".join(errs)
            bad += bool(errs)
            g = lambda k, f: format(sm[k], f) if k in sm else "-"
            print(f"{('serial' if t == 0 else t):>7} {rep:>4} {g('qap', '16.0f'):>16} {g('max_w', '12.0f'):>12} "
                  f"{g('lmax', '10.0f'):>10} {g('n_over', '7.0f'):>7} {g('wall_s', '9.2f'):>9}  {status}")
    qaps = {sm["qap"] for t in sums for sm, _ in sums[t] if "qap" in sm}
    if len(qaps) > 1:
        lo, hi = min(qaps), max(qaps)
        print(f"Note: QAP differs between runs (min {lo:.0f}, max {hi:.0f}, spread {(hi - lo) / lo * 100:.2f}%)")
    return bad


PHASES = [  # (solver output name, label, depth)
    ("Coarsening", "+-- Coarsening", 1),
    ("Contraction", "+-- Contraction", 1),
    ("Init. Part.", "+-- Initial partitioning", 1),
    ("Uncontraction", "+-- Uncontraction", 1),
    ("Rebalance", "+-- Rebalance", 1),
    ("Refinement", "+-- Refinement", 1),
    ("Label Prop.", "|   +-- Label propagation / Jet", 2),
    ("Quotient Graph", "|   +-- Quotient graph (FM)", 2),
    ("Flow", "|   +-- Flow", 2),
    ("Misc", "+-- Misc", 1),
]
PHASE_RE = re.compile(r"^\s*(Total solve time|Coarsening|Contraction|Init\. Part\.|Uncontraction|Rebalance|Refinement|"
                      r"Label Prop\.|Quotient Graph|Flow|Misc)\s*:\s*([0-9.eE+-]+)\s*$")


def parse_phases(text):
    """Wall-clock phase times (ms) printed by the solver: they do not sum the time of concurrent threads."""
    vals = {}
    for line in ANSI.sub("", text).splitlines():
        m = PHASE_RE.match(line)
        if m:
            vals[m.group(1)] = float(m.group(2))
    return vals


def phase_rows(runs):
    """Median over the runs, in the row format of print_table."""
    rows = {}
    if not runs or not all("Total solve time" in r for r in runs):
        return rows
    rows["TOTAL"] = [0, "TOTAL (solve time)", statistics.median(r["Total solve time"] for r in runs)]
    for name, label, depth in PHASES:
        vals = [r[name] for r in runs if name in r]
        if vals:
            rows[name] = [depth, label, statistics.median(vals)]
    return rows


def median_rows(runs):
    """Per row, the median time over the runs; depth and label come from the first run that has the row."""
    out = {}
    for r in runs:
        for key, (depth, label, _) in r.items():
            if key not in out:
                out[key] = [depth, label, statistics.median(x[key][2] for x in runs if key in x)]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--graph", default="../GraphRepo/graphs/nlpkkt120.graph")
    ap.add_argument("--hierarchy", default="24:2:72")
    ap.add_argument("--distance", default="1:2:3")
    ap.add_argument("--config", default="strong")
    ap.add_argument("--seed", default="0")
    ap.add_argument("--min-ms", type=float, default=50.0, help="hide rows with T1 below this")
    ap.add_argument("--mem-frac", type=float, default=0.9, help="address-space cap as fraction of RAM")
    ap.add_argument("--clean", action="store_true", help="wipe build-prof before building")
    ap.add_argument("--repeats", type=int, default=3, help="runs per thread count; rows use the median")
    ap.add_argument("--no-pin", action="store_true", help="do not set OMP_PROC_BIND=close / OMP_PLACES=cores")
    ap.add_argument("--no-serial", action="store_true",
                    help="skip the extra run of the default serial algorithm (1 thread, no --force-parallel-suite)")
    ap.add_argument("--no-build", action="store_true")
    ap.add_argument("--extra", nargs=argparse.REMAINDER, default=[], help="extra HeiProMap args")
    a = ap.parse_args()

    if not a.no_build:
        bd = ROOT / "build-prof"
        if a.clean and bd.exists():
            shutil.rmtree(bd)
        if not (bd / "CMakeCache.txt").exists():
            print("Configuring build-prof...", flush=True)
            subprocess.run(["cmake", "-S", str(ROOT), "-B", str(bd), "-DCMAKE_BUILD_TYPE=Release",
                            f"-DCMAKE_PREFIX_PATH={ROOT}/extern/local/tbb", "-DENABLE_PROFILER=ON",
                            "-DENABLE_ASSERTS=OFF", "-DENABLE_EXCEPTIONS=OFF",
                            *(["-DCMAKE_CXX_COMPILER_LAUNCHER=ccache"] if shutil.which("ccache") else [])],
                           check=True, stdout=subprocess.DEVNULL)
        print("Building HeiProMap (incremental, profiler on)...", flush=True)
        subprocess.run(["cmake", "--build", str(bd), "--parallel", str(os.cpu_count()),
                        "--target", "HeiProMap"], check=True)

    exe = ROOT / "build-prof" / "HeiProMap"
    runs = {t: [] for t in THREADS}
    sums = {t: [] for t in THREADS}
    phases = {t: [] for t in THREADS}
    env = dict(os.environ, HEIPROMAP_PROFILE="1", NO_COLOR="1")
    if not a.no_pin:
        env.setdefault("OMP_PROC_BIND", "close")
        env.setdefault("OMP_PLACES", "cores")
    serial_phases, serial_sums = [], []
    # t == 0 is the default serial algorithm: 1 thread without --force-parallel-suite
    for rep in range(a.repeats):  # interleaved, so drift hits all thread counts alike
        for t in ([0] if not a.no_serial else []) + THREADS:
            cmd = [str(exe), "--graph", a.graph, "--mapping", "/dev/null",
                   "--hierarchy", a.hierarchy, "--distance", a.distance,
                   "--imbalance", "0.03", "--config", a.config, "--seed", a.seed,
                   "--simple-refinement", "true"] + \
                  (["--force-parallel-suite", "true"] if t else []) + \
                  ["--threads", str(max(t, 1))] + a.extra
            print(f"Run {rep + 1}/{a.repeats}: " + (f"{t} thread(s)..." if t else "serial default (1 thread)..."), flush=True)
            p = subprocess.run(cmd, cwd=ROOT, env=env, capture_output=True, text=True,
                               preexec_fn=mem_guard(a.mem_frac))
            if p.returncode != 0:
                sys.exit(f"run with {t} threads failed ({p.returncode}):\n{p.stdout[-2000:]}\n{p.stderr[-2000:]}")
            if t == 0:
                serial_phases.append(parse_phases(p.stdout))
                sm = parse_summary(p.stdout)
                serial_sums.append((sm, check_summary(1, rep, sm)))
                continue
            rows = parse_profile(p.stdout)
            if not rows:
                sys.exit("no profiler rows parsed; was the build made with -p?")
            runs[t].append(rows)
            phases[t].append(parse_phases(p.stdout))
            sm = parse_summary(p.stdout)
            sums[t].append((sm, check_summary(t, rep, sm)))

    results = {t: median_rows(runs[t]) for t in THREADS}

    print_table(results, a.min_ms)
    phase_results = {t: phase_rows(phases[t]) for t in THREADS}
    if all(phase_results.values()):
        print("\nPhases (wall clock, as printed by the solver; the profiler rows above can sum the time of concurrent threads)")
        print_table(phase_results, 0.0)
    serial_rows = phase_rows(serial_phases)
    if serial_rows and all(phase_results.values()):
        print("\nSpeedup over the default serial algorithm (1 thread, no --force-parallel-suite; the T1 column above is the\n"
              "parallel algorithm run with 1 thread, which is slower than the serial default)")
        print("-" * 105)
        print(f"{'Scope':<50} {'Serial (ms)':>12} {'T1 par. (ms)':>13} {'Speedup 2T':>11} {'Speedup 4T':>11}")
        print("-" * 105)
        for key, (depth, label, ms_serial) in serial_rows.items():
            row = lambda t: phase_results[t].get(key)
            if not row(1) or not row(2) or not row(4) or ms_serial < 1.0:
                continue
            print(f"{label:<50} {ms_serial:>12.1f} {row(1)[2]:>13.1f} {ms_serial / row(2)[2]:>10.2f}x {ms_serial / row(4)[2]:>10.2f}x")
        print("-" * 105)
        sums[0] = serial_sums
    if print_summary(sums):
        print("\nERRORS detected in the runs above.")
        sys.exit(1)

if __name__ == "__main__":
    main()
