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

[Numerical results](results.json) include individual sample times and load readings (CPU 136 / 136-139, 5 rounds, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, `clang 21.1.0` C ASan+UBSan+LSan pass). Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.

## Verified Results & Active WIP (`results.json`, CPU 136 / 136-139)

- **`gauss1` (Active WIP vs Rust; beats C by `1.36x` and Go by `2.54x`):** Alien **11.36 ms** (down from checked-in parent `11.57 ms` via register-only `n=8` `leaf8` + `rho-turn1-8!` and PWF `fill8!` in `lib/bayes_nuts.aln`, keeping 100% matched `alien_arm.aln`; beats C 15.48 ms, Go 28.90 ms, Node 69.95 ms, Python/NumPy 1,002 ms; trails Rust 9.50 ms)
- **`gauss4` (Active WIP vs Rust; beats C and Go):** Alien **5.84 ms** (down from checked-in parent `6.08 ms`; beats C 6.03 ms, Go 11.63 ms by `1.99x`, Node 49.36 ms, Python/NumPy 597 ms; trails Rust 3.27 ms)
- **`logit1` / `logit4` (Active WIP vs Rust/C):** Alien **61.45 ms** / **25.39 ms** (parent `61.32` / `25.04 ms`; beats Go 84.32 / 32.98 ms, Node 139.99 / 76.01 ms, Python/NumPy 1,495 / 842 ms; C 42.00 / 15.87 ms, Rust 31.07 / 11.42 ms)
- **`advi` / `smc` (Active WIP vs Rust/C; `smc` beats Go):** Alien **12.92 ms** / **6.29 ms** (parent `12.94` / `6.34 ms`, via param-0 `__pwf` `chol-rows!`/`reparam-rows!`/`normal-fill!`/`fill4!`; `smc` beats Go `8.10 ms` while `advi` is within 2.0% of Go `12.67 ms`, both beating Node `40.17` / `79.59 ms` and Python/NumPy `218.2` / `206.1 ms`; C `7.26` / `5.39 ms`, Rust `6.44` / `4.77 ms`). Remaining headroom vs Rust verified in `perf`/`objdump` traces to indirect `rt_b_funcall` boxed-pair target calls, arena-allocated `Phase`/`Tree`/`f64-vec` records vs Rust's stack-allocated `[f64; 8]` arrays, and pure-Lisp `m/log`/`m/exp` vs glibc libm.
