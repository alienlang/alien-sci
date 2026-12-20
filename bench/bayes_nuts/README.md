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

[Numerical results](results.json) include individual sample times and load readings (CPU 48 / 48-51, 7 rounds). Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.

## Verified Results & Active WIP (`results.json`, CPU 48 / 48-51, 7 Rounds, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 36 arms have `med/min <= 1.056` (max Alien `1.055`), and Alien's suite geomean leads C `-O3` by **`1.10x`**.

- **`smc` (`#1` overall; beats Rust by `1.53x`, C by `1.60x`, and Go by `2.41x`):** Alien **3.42 ms** (vs Rust `5.22 ms`, C `5.46 ms`, Go `8.25 ms`, Node `62.21 ms`, Python/NumPy `212.54 ms`).
- **`gauss1` (`#1` overall; beats Rust by `1.04x`, C by `1.88x`, and Go by `3.45x`):** Alien **8.43 ms** (vs Rust `8.78 ms`, C `15.81 ms`, Go `29.09 ms`, Node `67.75 ms`, Python/NumPy `1,056.28 ms`).
- **`gauss4` (Active WIP vs Rust; beats C by `1.17x` and Go by `2.21x`):** Alien **5.21 ms** (vs C `6.09 ms`, Go `11.55 ms`, Node `49.66 ms`, Python/NumPy `474.41 ms`; trails Rust `3.19 ms`).
- **`logit1` / `logit4` (Active WIP vs Rust/C):** Alien **51.05 ms** / **22.02 ms** (beats Go `84.75` / `32.92 ms`, Node `143.52` / `75.56 ms`, Python/NumPy `1,591.17` / `716.09 ms`; C `42.46` / `15.79 ms`, Rust `30.03` / `11.29 ms`).
- **`advi` (Active WIP vs Rust/C; beats Go by `1.42x`):** Alien **8.97 ms** (beats Go `12.75 ms`, Node `40.42 ms`, Python/NumPy `221.78 ms`; C `7.41 ms`, Rust `6.29 ms`). Historical `results.json` baseline recorded prior to vectorized column-major logistic kernels and full-domain IEEE-754 sigmoid/log-sigmoid in `lib/bayes_limits.aln`.
