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
