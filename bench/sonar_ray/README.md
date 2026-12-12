# Stratified ocean acoustics benchmark

From the repository root, with `build/` on `PATH`:

```sh
scratch=$(mktemp -d)
./bench/sonar_ray/run.aln "$scratch" 0 5
```

Choose an idle logical CPU allowed by `taskset`. The benchmark requires GCC,
Clang with the sanitizer runtimes, Rust, Go, Node, and Python with NumPy.
Override executable paths with `SONAR_CC`, `SONAR_CLANG`, `SONAR_RUSTC`,
`SONAR_GO`, `SONAR_NODE` and `SONAR_PYTHON` if needed. An optional fourth
argument sets the output path instead of `bench/sonar_ray/results.json`.

The three measured batches are:

1. 50,000 cells of the Mackenzie polynomial and three-term Francois-Garrison absorption.
2. 500 launch angles over 50 km in a 16-layer Munk profile, including the dynamic Jacobian and boundary pressure.
3. Fifty trapped-mode solves followed by 200 ranges per solve, including both coherent and incoherent far-field pressure loss.

The Alien arm uses the strict public APIs. The five baselines share a scalar
numeric kernel. Python uses NumPy-backed buffers without vectorizing across
rays or frequencies. The timed algorithms include the same arc events,
Jacobian, monotone branch solves, shapes, and summation order. The five warmup
batches, compilation and process startup are excluded. Each Node measurement
is preceded by 250,000 property evaluations, 2,500 ray solves, and 50,000 modal
field evaluations. Per-arm process order rotates between rounds. Exact 32-bit
checksums over quantized output lanes are required, including for the sanitized
C source. The independent numerical oracles, not these quantized checksums,
are the accuracy gate.

See [results.json](results.json) for tool versions, flags, load averages,
checksums, raw per-process samples and median nanoseconds.

## Open Compiler Optimization Opportunities (Active WIP)

- **Pekeris trapped modes and TL (`3.60 ms` vs Rust `3.78 ms`, C `3.90 ms`)**: Alien ranks #1 across all six arms.
- **Mackenzie and Francois-Garrison (`2.96 ms` vs C `1.85 ms`, Rust `2.16 ms`, Go `3.39 ms`)**: L1-resident 256-cell `sonar-seawater-batch-into` halved heap allocations (`19.4 MB` to `9.8 MB`) and reduced runtime from `3.03 ms` to `2.96 ms` with identical `fxmod` fixture generation. Profiling shows 150,000 `ml.math_pure/exp` calls take `0.72 ms`; remaining gap vs C is per-element `f64-vec-set` checks in tile packing and `rt_b_f64_to_int` in `quant`, which are Active WIP.
- **16-layer Munk fan (`0.47 ms` vs C `0.32 ms`, Rust `0.36 ms`)**: `march-fan` carries 8 `f64` parameters (spilling 2 beyond the 6-register `f64` ABI) and per-step `f64-vec-ref` bounds checks; widening the internal `f64` register ABI and hoisting invariant profile bounds checks are Active WIP.
