# Plasma physics and ideal MHD benchmarks

The six single-thread arms use binary64 and the same fixed inputs, numerical methods, and checksum order. The Python arm uses NumPy to initialize cell grids and scalar Python loops for the kernels. Alien runs the checked public APIs; native arms specialize the fixed physical controls. These are end-to-end algorithm timings, not isolated instruction-throughput measurements.

- **Brio-Wu:** 400 cells, 250 fixed SSP-RK2 steps (`dt = 0.00025`, `dx = 0.0025`) with the monotonized-central limiter, Miyoshi-Kusano HLLD, and outflow boundaries. The checksum covers the seven conserved lanes in every cell.
- **Vay:** 1,000 particles, 500 updates of dimensionless proper momentum in a divergence-free magnetic bottle with a weak static electric field. The electric field exercises the implicit Vay solve rather than a magnetic-only rotation. The checksum covers all final positions and momenta.
- **Dispersion:** 20,000 evaluations across the two complex half-planes and 200 Newton solves for the fundamental Langmuir branch. The arms use the same 48 Weideman coefficients with analytic reflection and a near-real Taylor step. The checksum covers all real and imaginary results in order.

Each value is quantized by truncating `value * 1e6 + 0.25` toward zero. The digest folds each quantized value with XOR and multiplication modulo `2^32`; the JavaScript arm uses `Math.imul`, not BigInt. Every sample must reproduce the digest from a separate Clang C11 ASan+UBSan+LSan build.

From the repository root, put `build/` on `PATH` and run:

```sh
PATH="$PWD/build:$PATH" ./bench/plasma_mhd/run.aln
```

Choose a quiet CPU with `ALIEN_PLASMA_CPU`, a compiler with `ALIEN_CC` or `ALIEN_SANITIZER_CC`, or a NumPy installation with `ALIEN_PYTHON_BIN`. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. Node warms the kernels with 600 calls and runs each complete workload once before its timed call. Initialization and checksum computation are timed; process launch, compilation, and warmup are excluded. The runner rotates language order and writes [all samples, medians, tool versions, and uptime](results.json) only after sanitizer and checksum gates pass.

## Latest Verified Results (`results.json`, CPU 22, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms have `med/min <= 1.031` (max Alien `1.031`), and Alien sweeps **3/3 (`100%`) `#1`** across all six languages (`3.22x` equal-suite geomean vs best native):

- **Brio-Wu (`#1` overall):** Alien **2.46 ms** (**4.54x** vs Rust `11.16 ms`, **5.52x** vs C `13.57 ms`, **19.19x** vs Node `47.18 ms`, **21.31x** vs Go `52.38 ms`, **582.49x** vs Python/NumPy `1,431.88 ms`).
- **Vay (`#1` overall):** Alien **8.57 ms** (**4.03x** vs C `34.54 ms`, **4.17x** vs Rust `35.71 ms`, **4.77x** vs Node `40.89 ms`, **5.88x** vs Go `50.37 ms`, **100.74x** vs Python/NumPy `863.53 ms`).
- **Dispersion (`#1` overall):** Alien **1.72 ms** (**1.82x** vs C `3.12 ms`, **2.15x** vs Rust `3.69 ms`, **2.70x** vs Go `4.63 ms`, **2.74x** vs Node `4.71 ms`, **61.78x** vs Python/NumPy `106.06 ms`).
