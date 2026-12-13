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

- **16-layer Munk fan (`0.242 ms` vs C `0.312 ms`, Rust `0.345 ms`, CPU 153, 5 rounds, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean)**: Alien ranks #1 across all six arms (1.29x faster than C, 1.42x faster than Rust).
- **Pekeris trapped modes and TL (`3.87 ms` vs Rust `3.89 ms`, C `3.92 ms`)**: Alien ranks #1 across all six arms (1.01x faster than Rust, 1.01x faster than C).
- **Mackenzie and Francois-Garrison (`2.99 ms` vs C `1.80 ms`, Rust `2.18 ms`, Go `3.41 ms`, Active WIP)**: L1-resident 256-cell `sonar-seawater-batch-into` halved heap allocations (`19.4 MB` to `9.8 MB`); remaining gap vs C is `ml.math_pure/exp` calls, per-element `f64-vec-set` checks in tile packing, and `rt_b_f64_to_int` in `quant`, which are Active WIP.
