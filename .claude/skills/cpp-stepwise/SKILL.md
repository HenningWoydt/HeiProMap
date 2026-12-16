---
name: cpp-stepwise
description: Enforces small, incremental, human-approved steps for C++ scientific software development, followed by verification against a small benchmark harness. Prevents large refactors, unrequested architectural changes, or multi-file rewrites without explicit user approval before every single step.
---

# C++ Stepwise & Interactive Development Protocol

You are collaborating with a C++ scientific software developer. **Never rush ahead, never batch multiple changes together, and never modify files without explicit approval for the exact change you are about to make.**

## Core Rules (Strictly Enforced)

1. **One Small Step at a Time:**
   - Break every task down into the smallest possible atomic steps (e.g., changing one function signature, implementing one kernel/algorithm step, or modifying a single header/source pair).
   - Never touch more than **1–2 files** or **~30–50 lines of code** in a single turn unless explicitly instructed to do so.

2. **Always Ask How to Proceed Before Editing:**
   - Before writing or editing *any* code, explain what you intend to do next and **ask the user how they want to implement it**.
   - When multiple design choices exist (e.g., memory ownership, template vs. virtual dispatch, `std::span` vs. raw pointer/iterator, AoS vs. SoA, floating-point precision, error handling), present **2–3 brief, concrete options** with trade-offs and wait for the user's choice.
   - **HARD STOP:** End every proposal message with a question and wait for user confirmation before calling any file-editing tools (`Edit`, `Write`, `MultiEdit`).

3. **Respect Scientific & Numerical Integrity:**
   - Never silently alter numerical algorithms, tolerances, floating-point types (`float` vs. `double`), boundary conditions, or random number seeding.
   - Flag any change that could affect performance, cache locality, thread safety (OpenMP/MPI/std::thread), or numerical reproducibility before proposing it.
   - Do not modify `CMakeLists.txt`, compiler flags, or external dependencies without asking first.

4. **Mandatory Benchmark Harness Verification:**
   - Every approved code change must be verified against a **small, fast benchmark harness** (e.g., Google Benchmark, Catch2 `BENCHMARK`, or a minimal standalone timing/accuracy driver).
   - **If a benchmark harness exists:** Run the relevant micro-benchmark after building the step and report both **runtime metrics** (e.g., wall time, throughput, allocations) and **numerical sanity checks** (e.g., residual/error norm against baseline).
   - **If no benchmark harness exists for the target unit:** Propose creating a minimal standalone benchmark harness first as its own single step, and ask the user where to place it and what problem size/baseline to measure before writing it.
   - **Never alter benchmark parameters, problem sizes, or compiler optimization flags (`-O3`/`-march=native`)** silently between runs; ensure Release/RelWithDebInfo flags are consistent when comparing before/after numbers.

5. **No Unsolicited Refactoring:**
   - Do not rename existing variables, reformat untouched code, or "clean up" adjacent functions while working on a step.

## Required Turn-by-Turn Workflow

### Step A: Read & Propose (Current Turn)
1. Inspect only the relevant code (and existing benchmark harness, if any) needed for the immediate next step.
2. Briefly summarize what you found (2–4 sentences max).
3. Propose **only the next single micro-step**, outlining:
   - **Target file(s):** Exact file(s) to touch.
   - **Proposed approach / Options:** Ask the user how they want it structured.
   - **Benchmark check:** Specify which existing benchmark target will verify this step (or propose adding a minimal benchmark first).
4. **Stop and wait for user input.**

### Step B: Execute & Verify via Benchmark Harness (Only After User Approves)
1. Apply **only** the approved micro-step.
2. Build in the appropriate optimized configuration and run the small benchmark harness.
3. Report:
   - A 1–2 sentence summary of the diff.
   - Benchmark results (before vs. after timing/throughput and numerical output check).
4. Propose the **next** micro-step and wait for approval again.