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
