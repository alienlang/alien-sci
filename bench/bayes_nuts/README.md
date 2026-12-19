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

All arms run their own implementations on contiguous numerical rows. The timed interval includes model construction, inference, and output checksumming; it excludes process startup and compilation. V8 runs three untimed passes in the same process, retaining its workers for the timed fourth pass. Other arms are timed in fresh processes; they include thread/process or runtime-pool setup if needed. Python uses NumPy with BLAS pinned to one thread per process. Native flags are Alien `-O2`, C `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`.

[Numerical results](results.json) include individual sample times and load readings (CPU 32 / 32-35, 7 rounds). Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.

## Verified Results & Active WIP (`results.json`, CPU 32 / 32-35, 7 Rounds, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All compiled and NumPy arms have `med/min <= 1.032` (max Alien `1.032`; Node `smc` `1.276` without affecting rank).

- **`smc` (`#1` overall; beats Rust by `1.32x`, C by `1.36x`, and Go by `2.07x`):** Alien **3.96 ms** (vs Rust `5.23 ms`, C `5.39 ms`, Go `8.19 ms`, Node `79.38 ms`, Python/NumPy `213.53 ms`).
- **`gauss1` (`+2.1%` near-tie vs Rust; beats C by `1.72x` and Go by `3.22x`):** Alien **9.00 ms** (vs Rust `8.82 ms`, C `15.52 ms`, Go `28.98 ms`, Node `66.25 ms`, Python/NumPy `1,044.27 ms`).
- **`gauss4` (Active WIP vs Rust; beats C by `1.13x` and Go by `2.13x`):** Alien **5.37 ms** (vs C `6.08 ms`, Go `11.46 ms`, Node `50.54 ms`, Python/NumPy `471.46 ms`; trails Rust `3.21 ms`).
- **`logit1` / `logit4` (Active WIP vs Rust/C):** Alien **52.98 ms** / **22.54 ms** (beats Go `85.08` / `33.01 ms`, Node `136.86` / `74.50 ms`, Python/NumPy `1,589.41` / `713.72 ms`; C `42.56` / `15.81 ms`, Rust `29.93` / `11.27 ms`).
- **`advi` (Active WIP vs Rust/C; beats Go by `1.36x`):** Alien **9.39 ms** (beats Go `12.72 ms`, Node `40.71 ms`, Python/NumPy `220.16 ms`; C `7.25 ms`, Rust `6.30 ms`). Remaining headroom vs Rust traces to indirect `rt_b_funcall` target calls, arena-allocated state records vs Rust stack arrays, and pure-Lisp `m/log`/`m/exp` vs glibc libm.
