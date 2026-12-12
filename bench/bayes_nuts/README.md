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

[Numerical results](results.json) include individual sample times and load readings (CPU 16 / 16-19, 5 rounds, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, `clang 21.1.0` C ASan+UBSan+LSan pass). Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.

## Verified Results & Active WIP (`results.json`, CPU 16 / 16-19)

- **`gauss1` (Active WIP vs Rust):** Alien **11.57 ms** (down from 11.96 ms via fused `kick-drift!`, scratch-free `leaf-kk-go!`, unboxed `lp` finiteness check, and 4x-unrolled `gauss!`; beats C 15.36 ms by `1.33x`, Go 28.88 ms by `2.50x`, Node 65.69 ms, Python/NumPy 1,003.12 ms; trails Rust 9.41 ms)
- **`gauss4` (Active WIP vs Rust/C):** Alien **6.08 ms** (down from 6.23 ms; beats Go 11.40 ms, Node 48.74 ms, Python/NumPy 605.06 ms; C 6.02 ms, Rust 3.29 ms)
- **`logit1` / `logit4` (Active WIP vs Rust/C):** Alien **61.32 ms** / **25.04 ms** (beats Go 84.68 / 32.89 ms, Node 135.67 / 74.91 ms, Python/NumPy 1,498.01 / 833.81 ms; C 42.31 / 15.67 ms, Rust 31.19 / 11.40 ms)
- **`advi` / `smc` (Active WIP vs Rust/C/Go):** Alien **12.94 ms** / **6.34 ms** (beats Node `41.21` / `78.80 ms` and Python/NumPy `214.84` / `208.04 ms`; `smc` beats Go `8.10 ms` while `advi` trails Go `12.66 ms` by `2.2%`; Rust `6.10` / `4.89 ms`, C `7.29` / `5.41 ms`). Remaining headroom vs Rust traces to indirect `rt_b_funcall` boxed-pair target calls and arena-allocated `Phase`/`Tree`/`f64-vec` records vs Rust's stack-allocated `[f64; 8]` arrays.
