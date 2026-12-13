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

- **Pinned CPU 151 medians (`results.json`, 3 rounds, GCC 15.2.1, Clang 21.1.0 ASan+UBSan+LSan clean):**
  - **Rayleigh dispersion (`8.37 ms` vs Rust `7.80 ms` = `1.07x`; beats C `10.06 ms` by `1.20x` and Go `12.32 ms`):** Regressed vs prior checked-in runs where Alien led Rust; Active WIP vs Rust (`7.80 ms`).
  - **Complex Zoeppritz (`2.87 ms` vs C `1.68 ms`, Rust `2.01 ms`, Go `2.08 ms`):** Beats Node (`5.65 ms`) and Python (`138.47 ms`); remaining gap (`1.70x` vs C, `1.42x` vs Rust) is per-lane `f64-vec-set` bounds checks across 7 input and 13 output writes per angle plus unboxed `roundsd`/`cvttsd2si` lowering (Active WIP).
  - **Layered tau-p and Geiger LM (`2.29 ms` vs Rust `2.18 ms` = `1.05x`; beats C `2.35 ms` and Go `2.62 ms`):** Remaining ~5% headroom vs Rust is per-access `f64-vec-ref` bounds checks in `ray-shoot*` and `normal-ws!` (Active WIP).
