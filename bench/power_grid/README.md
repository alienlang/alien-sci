# Dense power-grid benchmark

Run `./bench/power_grid/run.aln <scratch-parent> <logical-cpu> [rounds] [out-json]` from the repository root after `make tools`. The runner requires `alien-run` in `PATH` and checks every arm before writing a result. Override tool paths with `POWER_CC`, `POWER_CLANG`, `POWER_RUSTC`, `POWER_GO`, `POWER_NODE` and `POWER_PYTHON`. Python needs NumPy; Clang needs its ASan, UBSan and LSan runtimes. The measured results and individual samples are in [`results.json`](results.json).

## Workloads

- AC: Twenty independent flat-start 64-bus cases on a 64-line ring with 36 chords. Each case removes a different chord, changes the load profile, and solves the full polar Newton equations with an analytic Jacobian, partial-pivot elimination, and a residual-decreasing step. The non-slack buses include four PV buses. The residual target is `7e-13` pu.
- DC: Full PTDF and N-1 LODF, including graph connectivity with each line removed. All 100 lines are initially in service. One reduced matrix inverse supplies both sets of factors. The connectivity pass also emits exact island flags independent of the numerical denominator.
- Fault: Grounded 64-bus sequence Ybus matrices are inverted with complex Gauss-Jordan partial pivoting. The sweep solves an SLG and three-phase fault at each bus, with `Zf = 0.015 + j0.02`, and recovers post-fault phase voltages at every bus.

Each arm uses binary64 phasors and packed numeric arrays or native structs. The real solve performs Gaussian elimination on the augmented system and back substitution. NumPy vectorizes the same row operations and dense products; it does not call a different `numpy.linalg` factorization. The complete real and imaginary output lanes (NR voltages and injections, PTDF and LODF, sequence inverses and phase currents/voltages) are quantized to `1e-7`, rounded away from zero on ties, and hashed in order with wrapping 32-bit arithmetic. The DC checksum also includes every island flag. Expected AC, DC and fault checksums are `3289538086`, `4003355197`, and `134699654`.

## Measurement

The runner rotates arm order and records `uptime` around each round. One logical CPU is pinned, numerical library thread counts are one, and process start and warmup are excluded. Timings include fixture construction and checksums. Node uses `Float64Array`, `Int32Array`, `Math.imul` and `performance.now()` (no `BigInt`); it warms 500 NR scenario calls, 500 complete DC runs and 500 complete fault sweeps before measuring. The Alien arm includes checked library entrypoints; baseline fixtures are trusted, so their fixed-shape adapters need not handle hostile input.

- Alien: `-O2 --strict-types`, with clock access only in the benchmark.
- C: `-std=c11 -O3 -march=native -ffp-contract=fast`.
- Rust: `-C opt-level=3 -C target-cpu=native`.
- Go: `GOAMD64=v3` with CGO off.
- Node and NumPy: actual interpreter executables rather than launch wrappers.
- Clang C11 separately checks all outputs under `-Wall -Wextra -Werror` and ASan, UBSan and LSan. Sanitizer timings are not samples.

## Open Compiler Optimization Opportunities (Active WIP)

On the current compiler (`build/alien -O2`), 64-bus AC Newton-Raphson ranks `#1` across all six arms (`13.05 ms` vs C `15.04 ms` / Rust `18.25 ms`), DC PTDF/LODF stays close to Rust (`273 us` vs Rust `264 us`, C `190 us`, Go `366 us`), and short-circuit Zbus/fault sweep (`1.23 ms` vs C `554 us` / Rust `744 us`, with `zbus` lowered to zero-spill 256-bit AVX2 `zfuse2-re`/`zfuse2-im` cutting Zbus time from `1.09 ms` to `0.80 ms`) retains compiler headroom verified via disassembly:

- **Fused 2-store AVX2 + FMA (`vfmadd231pd`) for complex SoA updates:** `zfuse2-re` and `zfuse2-im` now emit pure 256-bit AVX2 (`vmovupd`, `vmulpd`, `vsubpd`) with zero `%gs` argument spills, but run two separate real/imaginary passes without fused `vfmadd231pd` and spend ~0.28 ms across 128 per-fault allocations in `sweep` plus `rt_b_f64_to_int` hashing; single-pass 2-store AVX2+FMA lowering and unboxed `cvttsd2si` are Active WIP.
- **Stack/arena-allocated temporary `f64-vec` buffers and gather bounds-check hoisting:** DC PTDF/LODF performs heap allocations for temporary work matrices (`augment`, `ptdf`, `lodf`) and 20,000 indexed endpoint gathers in `lodf-row-fused` (each with runtime bounds checks), whereas C keeps all 64-bus scratch matrices on the stack with unchecked indexing; stack promotion and gather BCE are Active WIP.

