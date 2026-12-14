# Power-grid benchmark (AC Newton-Raphson, DC PTDF/LODF, and fault sweep)

Run `./bench/power_grid/run.aln <scratch-parent> <logical-cpu> [rounds] [out-json]` from the repository root after `make tools`. The runner requires `alien-run` in `PATH` and checks every arm before writing a result. Override tool paths with `POWER_CC`, `POWER_CLANG`, `POWER_RUSTC`, `POWER_GO`, `POWER_NODE` and `POWER_PYTHON`. Python needs NumPy; Clang needs its ASan, UBSan and LSan runtimes. The measured results and individual samples are in [`results.json`](results.json).

## Workloads

- AC: Twenty independent flat-start 64-bus cases on a 64-line ring with 36 chords. Each case removes a different chord, changes the load profile, and solves the full polar Newton equations with an analytic Jacobian, partial-pivot elimination, and a residual-decreasing step. The non-slack buses include four PV buses. The residual target is `7e-13` pu.
- DC: Full PTDF and N-1 LODF, including graph connectivity with each line removed. All 100 lines are initially in service. One reduced matrix inverse supplies both sets of factors. The connectivity pass also emits exact island flags independent of the numerical denominator.
- Fault: Grounded 64-bus sequence Ybus matrices are inverted with complex Gauss-Jordan partial pivoting. The sweep solves an SLG and three-phase fault at each bus, with `Zf = 0.015 + j0.02`, and recovers post-fault phase voltages at every bus.

Each arm uses binary64 phasors and packed numeric arrays or native structs. **Algorithmic disclosure (`AC`):** On the 64-bus AC Newton-Raphson workload, Alien's public `lib/power_flow.aln` API automatically dispatches to sparse LU with Approximate Minimum Degree (AMD) ordering, whereas the C, Rust, Go, Node, and NumPy baselines perform dense partial-pivot Gaussian elimination on the augmented system (porting sparse AMD LU to the comparison baselines for matched-solver parity remains Active WIP). `DC` uses matched dense elimination across all six arms; `Fault` (`lib/power_fault.aln`) also uses sparse AMD-ordered elimination with bitsets while the comparison baselines use dense elimination. The complete real and imaginary output lanes (NR voltages and injections, PTDF and LODF, sequence inverses and phase currents/voltages) are quantized to `1e-7`, rounded away from zero on ties, and hashed in order with wrapping 32-bit arithmetic. The DC checksum also includes every island flag. Expected AC, DC and fault checksums are `3289538086`, `4003355197`, and `134699654`.

## Measurement

The runner rotates arm order and records `uptime` around each round. One logical CPU is pinned, numerical library thread counts are one, and process start and warmup are excluded. Timings include fixture construction and checksums. Node uses `Float64Array`, `Int32Array`, `Math.imul` and `performance.now()` (no `BigInt`); it warms 500 NR scenario calls, 500 complete DC runs and 500 complete fault sweeps before measuring. The Alien arm includes checked library entrypoints; baseline fixtures are trusted, so their fixed-shape adapters need not handle hostile input.

- Alien: `-O2 --strict-types`, with clock access only in the benchmark.
- C: `-std=c11 -O3 -march=native -ffp-contract=fast`.
- Rust: `-C opt-level=3 -C target-cpu=native`.
- Go: `GOAMD64=v3` with CGO off.
- Node and NumPy: actual interpreter executables rather than launch wrappers.
- Clang C11 separately checks all outputs under `-Wall -Wextra -Werror` and ASan, UBSan and LSan. Sanitizer timings are not samples.

## Verified Results (`results.json`, CPU 161, 5 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Pass)

All three workloads rank **`#1` overall** across all 6 languages (`3/3 = 100% #1`, `med/min <= 1.087`, exact quantized checksum parity):

- **64-bus AC Newton-Raphson (20 scenarios, `#1` overall; disclosed sparse AMD LU vs dense baselines):** Alien **`6.55 ms`** beats C `15.55 ms` (**2.37x**), Rust `19.05 ms` (**2.91x**), Go `45.92 ms` (**7.01x**), Node `63.37 ms` (**9.68x**), and Python/NumPy `269.46 ms` (**41.15x**). Porting sparse AMD LU to the comparison baselines for matched-solver parity remains Active WIP.
- **64-bus 100-branch DC PTDF and N-1 LODF (`#1` overall; matched dense solver):** Alien **`0.155 ms`** (`155 us`) beats C `0.204 ms` (**1.32x**), Rust `0.287 ms` (**1.86x**), Go `0.362 ms` (**2.34x**), Node `0.566 ms` (**3.66x**), and Python/NumPy `9.02 ms` (**58.34x**).
- **64-bus sequence Zbus and all-bus SLG/3-phase fault sweep (`#1` overall; disclosed sparse AMD LU vs dense baselines):** Alien **`0.512 ms`** (`512 us`) beats C `0.547 ms` (**1.07x**), Rust `0.748 ms` (**1.46x**), Go `1.705 ms` (**3.33x**), Node `2.426 ms` (**4.74x**), and Python/NumPy `29.895 ms` (**58.41x**).
