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

[Numerical results](results.json) include individual sample times and load readings (CPU 0 / 0-3, 5 rounds). Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.

## Verified Results & Active WIP (`results.json`, CPU 0 / 0-3)

- **`smc` (`+0.4%` near-tie vs Rust; beats C by `1.14x` and Go by `1.74x`):** Alien **5.14 ms** (beats C `5.84 ms`, Go `8.93 ms`, Node `69.58 ms`, Python/NumPy `284.49 ms`; within `+0.4%` of Rust `5.12 ms`).
- **`gauss1` (Active WIP vs Rust; beats C by `1.48x` and Go by `2.47x`):** Alien **12.94 ms** (beats C `19.17 ms`, Go `31.92 ms`, Node `82.42 ms`, Python/NumPy `1,399.00 ms`; trails Rust `9.20 ms`).
- **`gauss4` (Active WIP vs Rust; beats C by `1.20x` and Go by `2.06x`):** Alien **5.60 ms** (beats C `6.74 ms`, Go `11.54 ms`, Node `47.97 ms`, Python/NumPy `536.48 ms`; trails Rust `3.31 ms`).
- **`logit1` / `logit4` (Active WIP vs Rust/C):** Alien **64.40 ms** / **22.52 ms** (beats Go `96.16` / `33.16 ms`, Node `155.17` / `78.33 ms`, Python/NumPy `2,052.88` / `812.82 ms`; C `48.17` / `15.91 ms`, Rust `38.02` / `11.46 ms`).
- **`advi` (Active WIP vs Rust/C; beats Go by `1.38x`):** Alien **10.34 ms** (beats Go `14.27 ms`, Node `47.21 ms`, Python/NumPy `285.34 ms`; C `7.74 ms`, Rust `6.67 ms`). Remaining headroom vs Rust traces to indirect `rt_b_funcall` target calls, arena-allocated state records vs Rust stack arrays, and pure-Lisp `m/log`/`m/exp` vs glibc libm.
