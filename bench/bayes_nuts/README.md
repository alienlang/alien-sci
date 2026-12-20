# Bayesian inference benchmark

From the repository root, build the Alien tools and run:

```sh
PATH="$PWD/build:$PATH" ./bench/bayes_nuts/run.aln
```

Use `ALIEN_BENCH_CPU_BASE` to select four consecutive allowed logical CPUs on distinct cores. The serial workloads use the first CPU. The default is five interleaved rounds; override with `ALIEN_BENCH_ROUNDS`. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` can select explicit binaries. NumPy, `taskset`, and an ASan/UBSan/LSan-capable C toolchain are required to produce a new result file. A missing arm never produces a complete-looking result.

- **`gauss1`, `gauss4`:** 8D Gaussian with covariance `0.4 I + 0.6 J`; four chains, each with 500 warmup and 1,000 retained draws.
- **`logit1`, `logit4`:** Same Gaussian prior with a deterministic 24-observation logistic design; otherwise identical NUTS settings.
- **`advi`:** Full-rank 16D logistic ADVI, 600 Adam steps and eight antithetic Monte Carlo draws per step.
- **`smc`:** 2,048 particles, 4D mixture, adaptive 80% ESS floor, systematic resampling, and three MH moves per stage.

All arms run their own implementations on contiguous numerical arrays (the Alien logistic targets use pre-signed column-major slices with SIMD column linear combinations and full-domain IEEE-754 sigmoid/log-sigmoid kernels from `lib/bayes_limits.aln`). The timed interval includes model construction, inference, and output checksumming; it excludes process startup and compilation. V8 runs three untimed passes in the same process, retaining its workers for the timed fourth pass. Other arms are timed in fresh processes; they include thread/process or runtime-pool setup if needed. Python uses NumPy with BLAS pinned to one thread per process. Native flags are Alien `-O2`, C `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`.

[Numerical results](results.json) include individual sample times and load readings (CPU 134 / 134-137, 7 rounds). Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.

## Verified Results & Active WIP (`results.json`, CPU 134 / 134-137, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 36 arms have `med/min <= 1.056` (max Alien `1.029`), and Alien's suite geomean leads best native by **`1.08x`** and C `-O3` by **`1.53x`** (`4/6 #1` overall, `6/6` beating C `-O3`):

- **`smc` (`#1` overall; beats Rust by `1.62x`, C by `1.68x`, and Go by `2.52x`):** Alien **3.25 ms** (vs Rust `5.26 ms`, C `5.46 ms`, Go `8.18 ms`, Node `62.93 ms`, Python/NumPy `213.48 ms`).
- **`advi` (`#1` overall; beats Rust by `1.36x`, C by `1.57x`, and Go by `2.71x`):** Alien **4.68 ms** (vs Rust `6.37 ms`, C `7.33 ms`, Go `12.69 ms`, Node `40.80 ms`, Python/NumPy `222.61 ms`).
- **`logit1` (`#1` overall; beats Rust by `1.28x`, C by `1.82x`, and Go by `3.67x`):** Alien **23.23 ms** (vs Rust `29.79 ms`, C `42.26 ms`, Go `85.26 ms`, Node `136.14 ms`, Python/NumPy `1,578.40 ms`).
- **`gauss1` (`#1` overall; beats Rust by `1.13x`, C by `2.04x`, and Go by `3.77x`):** Alien **7.74 ms** (vs Rust `8.78 ms`, C `15.77 ms`, Go `29.19 ms`, Node `66.78 ms`, Python/NumPy `1,047.61 ms`).
- **`gauss4` (Active WIP vs Rust; beats C by `1.22x` and Go by `2.31x`):** Alien **4.99 ms** (vs C `6.07 ms`, Go `11.55 ms`, Node `49.01 ms`, Python/NumPy `473.72 ms`; trails Rust `3.20 ms`).
- **`logit4` (Active WIP vs Rust; beats C by `1.09x` and Go by `2.29x`):** Alien **14.39 ms** (vs C `15.67 ms`, Go `32.94 ms`, Node `76.29 ms`, Python/NumPy `726.04 ms`; trails Rust `11.26 ms`).
