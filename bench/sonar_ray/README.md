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

## Latest Verified Results (CPU 145, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (`med/min <= 1.15`, exact quantized checksum parity):

- **Mackenzie and Francois-Garrison (`w0`, `#1` overall):** Alien **1.49 ms** (**1.24x** faster than C `1.86 ms`, **1.47x** Rust `2.20 ms`, **2.33x** Go `3.47 ms`).
- **16-layer Munk fan (`w1`, `#1` overall):** Alien **0.255 ms** (**1.23x** faster than C `0.314 ms`, **1.34x** Rust `0.343 ms`, **1.78x** Go `0.453 ms`).
- **Pekeris trapped modes and TL (`w2`, `#1` overall):** Alien **2.98 ms** (**1.29x** faster than Rust `3.85 ms`, **1.34x** C `3.98 ms`, **1.37x** Go `4.10 ms`).
