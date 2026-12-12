# Computational seismology benchmark

Run from the repository root after building the native tools. Select an idle logical CPU from the current affinity set and an existing writable scratch directory:

```sh
PATH="$PWD/build:$PATH" ./bench/seis_ray/run.aln "$TMPDIR" 0 3
```

The runner tests all three workloads with Clang C11, warnings as errors, ASan, UBSan and LSan before recording results. A toolchain without sanitizer runtimes cannot publish results. Set `SEIS_CC`, `SEIS_CLANG`, `SEIS_RUSTC`, `SEIS_GO`, `SEIS_NODE` or `SEIS_PYTHON` to select alternate executables. Python must have NumPy installed. Timed JavaScript and Python use the real interpreters, not version-manager or launcher wrappers.

- **Rayleigh:** 200 frequencies through a six-layer crust, with the five-component Dunkin compound, sign brackets, Brent-Dekker and local phase-root differentiation for group velocity.
- **Zoeppritz:** 20,000 P incidence angle/interface pairs, including two transmitted critical angles in a slow-to-fast interface. Hashes all eight complex component lanes and four flux fractions.
- **Location:** 100 layered events with 12 mixed P/S stations, including tau-p synthesis, a safeguarded tangent-parameter Newton solve, damped Geiger updates, and formal covariance.

All arms use binary64 kernels and the same quantized 32-bit checksums. The comparison uses the production Alien APIs and scalar foreign implementations emitted from the typed Python kernel into C11, Rust, Go, and Node. The Python arm uses NumPy-owned buffers with scalar indexing; it does not change the algorithms via vectorization or call native seismology code. The runner pins all arms to the same logical CPU, excludes five warmed runs of each full workload, rotates ordering, and records individual timings and load averages in [`results.json`](results.json). These are comparisons of the complete APIs, including validation and result allocation, not isolated libm timings.

## Open Compiler Optimization Opportunities (Active WIP)

- **Rayleigh dispersion:** Alien ranks #1 (`7.75 ms` vs Rust `7.99 ms`, C `9.86 ms`).
- **Complex Zoeppritz (`3.09 ms` vs C `1.67 ms`, Rust `1.89 ms`):** Prevalidated `SeisInterface` (`seis-zoeppritz-iface-into`) eliminated per-angle heap allocation and reduced Zoeppritz from `3.87 ms` to `3.09 ms` using 1 batch division per angle. Disassembly of `scatter-iface-core` shows 13 per-lane `f64-vec-set` nursery/writability/bounds checks (~325 instructions/angle) plus boxed `rt_b_f64_to_int` calls inside `mark-n`; hoisting shared writability/length checks across sequential constant-index writes and unboxed `cvttsd2si` lowering are Active WIP.
- **Layered tau-p and Geiger LM (`2.36 ms` vs Rust `2.14 ms`, C `2.32 ms`):** `seis-ray-direct-into` and unrolled 5-layer `ray-shoot5` reduced location time from `2.48 ms` to `2.36 ms` (beating Go `2.55 ms`); remaining ~10% headroom vs Rust is per-access `f64-vec-ref` bounds checks in `ray-shoot*` and `normal-ws!`, which is Active WIP.
