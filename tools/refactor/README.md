# Refactoring checks for the Waver refiners

Scripts that verify a refactoring step: same results bit for bit, and no slowdown. Generated files (traces,
temporary mappings) go to `build/refactor/`.

| Script | What it does |
|---|---|
| `refactor_check.py --check` | Runs 4 cases with `--trace-hash 1` and compares metrics and trace hash with `refactor_ref.json`. `--save` writes a new reference (only from a commit known to be good). |
| `first_diff.py <ref.trace> <cur.trace>` | The first differing trace line of a case that differs. |
| `ab.py <total\|message\|chain\|profile:<Name>> <bin_a> <bin_b> [runs] [cases...]` | A/B timing of two binaries, alternating runs, medians. `message`/`chain` sum the refiner's own time; `profile:WaverScatterRefinement` reads any refiner's time from the profiler table. |
| `chain_phases.py <bin>... <runs>` | Phase 1 and phase 2 time of chain refinement on scale_free_ba_16k. |
| `perf_counters.py <bin>... <runs>` | Instructions, cycles and branch misses of single-thread runs pinned to one P-core. |

Workflow per step: build the old binary and keep a copy, build the new one, run `refactor_check.py --check`,
then `ab.py`. 8-thread timings differ by 1–6% from code layout alone; when `ab.py` shows a difference, check with
`perf_counters.py` whether the instruction count changed (more work) or only the cycles (layout).

Release builds use `-Ofast`, so moving floating-point code into a helper of its own can change results even with
an identical body. Force-inline such helpers with `inline __attribute__((always_inline))`.

The graph and topology paths are those of `tools/waver_benchmark.py`'s machine; `perf_counters.py` needs
`kernel.perf_event_paranoid` ≤ 1.
