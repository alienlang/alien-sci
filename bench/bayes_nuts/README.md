# Bayesian inference benchmark

From the repository root, build the Alien tools and run:

```sh
PATH="$PWD/build:$PATH" ./bench/bayes_nuts/run.aln
```

Use `ALIEN_BENCH_CPU_BASE` to select four consecutive allowed logical CPUs on distinct cores. The serial workloads use the first CPU. The default is five interleaved rounds; override with `ALIEN_BENCH_ROUNDS`. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` can select explicit binaries. NumPy, `taskset`, and an ASan/UBSan/LSan-capable C toolchain are required to produce a new result file. A missing arm never produces a complete-looking result.

| Workload | Fixed inputs |
|---|---|
| `gauss1`, `gauss4` | 8D Gaussian with covariance `0.4 I + 0.6 J`; four chains, each with 500 warmup and 1,000 retained draws. |
| `logit1`, `logit4` | Same Gaussian prior with a deterministic 24-observation logistic design; otherwise identical NUTS settings. |
| `advi` | Full-rank 16D logistic ADVI, 600 Adam steps and eight antithetic Monte Carlo draws per step. |
| `smc` | 2,048 particles, 4D mixture, adaptive 80% ESS floor, systematic resampling, and three MH moves per stage. |

All arms run their own implementations on contiguous numerical rows. The timed interval includes model construction, inference, and output checksumming; it excludes process startup and compilation. V8 runs three untimed passes in the same process, retaining its workers for the timed fourth pass. Other arms are timed in fresh processes; they include thread/process or runtime-pool setup if needed. Python uses NumPy with BLAS pinned to one thread per process. Native flags are Alien `-O2`, C `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`.

[Numerical results](results.json) include individual sample times and load readings. Exact cross-language checksums cover all ADVI and SMC output lanes truncated to `1e-5` resolution. NUTS trajectories can branch differently under different libm or FMA policies: the cross-language checksum covers pooled marginal means and standard deviations, rounded to the nearest quarter. A separate per-arm checksum covers every NUTS draw, the adapted metric and final step at `1e-5` resolution; that checksum must match across repetitions and 1-core/4-core modes. The [pure oracle](../../tests/exp_bayes_nuts_test.aln) checks bit-exact Alien serial/parallel output and uses substantially tighter numerical tolerances than the benchmark checksum.
