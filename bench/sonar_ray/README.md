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

## Latest Verified Results (CPU 60, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (all 18 arms `med/min <= 1.138`, max Alien `1.022`, exact quantized checksum parity, `1.88x` equal-suite geomean vs best native):

- **Mackenzie and Francois-Garrison (`w0`, `#1` overall):** Alien **1.21 ms** (**1.51x** faster than C `1.83 ms`, **1.78x** Rust `2.16 ms`, **2.80x** Go `3.39 ms`, **4.38x** Node `5.32 ms`, **70.68x** Python/NumPy `85.76 ms`).
- **16-layer Munk fan (`w1`, `#1` overall):** Alien **0.125 ms** (**2.60x** faster than C `0.325 ms`, **2.72x** Rust `0.339 ms`, **3.46x** Go `0.432 ms`, **3.65x** Node `0.455 ms`, **104.39x** Python/NumPy `13.03 ms`).
- **Pekeris trapped modes and TL (`w2`, `#1` overall):** Alien **2.25 ms** (**1.70x** faster than Rust `3.82 ms`, **1.74x** C `3.91 ms`, **1.79x** Go `4.04 ms`, **2.56x** Node `5.77 ms`, **22.04x** Python/NumPy `49.61 ms`).
