# Nonlinear filtering and planar SLAM benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU_BASE=0 ./bench/slam/run.aln
```

The executable driver preflights each tool, compiles standalone Alien, C, Rust, and Go programs, and probes NumPy before starting the Python arm. Node and Python run their source directly. Set `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` to override tool discovery. The sanitizer compiler must have its ASan, LSan, and UBSan runtimes installed. `ALIEN_BENCH_ROUNDS` defaults to 7. Choose an available, otherwise idle logical CPU. Python BLAS and Go are restricted to one thread. All arms use the same CPU; arm order rotates by one position each round. The medians are end-to-end process wall time in milliseconds, including runtime startup and checksum formatting but excluding compilation. Uptime is recorded before and after measurement.

- **UKF:** 500 nonlinear predict/update steps in six state dimensions, using Merwe sigma points and two position observations. Checks every posterior mean lane and covariance diagonal. The references use a direct 2-by-2 gain solve or NumPy's solve; Alien uses Cholesky.
- **PF:** 200 steps over a deterministic 2,000-particle grid with noisy proposals, two range beacons, stabilized log weights, and seeded systematic resampling. Checks the final weighted mean, covariance, and effective sample size.
- **Graph:** 256 planar poses and 400 odometry/loop-closure factors with deterministic noise; up to ten LM attempts. All implementations use the same principal SE(2) residual, analytic additive Jacobians, fixed anchor, and strict cost acceptance. Alien uses canonical CSR and block-Jacobi PCG. NumPy uses COO-reduced sparse operations; the scalar references use edge-block matrix-vector products. The reference preconditioner is scalar Jacobi. Checks final chi-square and every one of the 768 pose lanes.

Checks compare the entire sequence of decimal integers obtained by rounding each sampled lane to a grid of `1e-5` (half ties away from zero). The table prints the SHA-256 of the common transcript. Any transcript disagreement fails the runner before it reports parity. This is distinct from the unrounded IEEE-bit parity in the library package test suite.

## Reference Results (5 Interleaved Rounds, Pinned Core)

Fresh pinned medians are recorded in `bench/slam/results.json` (GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms):

- **`ukf`:** Alien `-O2` 6.74 ms wall (1.88 ms inner kernel; C 4.67 ms, Rust 5.13 ms, Go 6.08 ms, Node 79.31 ms, Python 132.13 ms).
- **`pf`:** Alien `-O2` 21.92 ms (C 20.38 ms, Rust 20.23 ms, Go 26.28 ms, Node 95.58 ms, Python 226.74 ms).
- **`graph`:** Alien `-O2` 38.87 ms (#1; C 46.64 ms, Rust 46.49 ms, Go 138.49 ms, Node 252.50 ms, Python 316.90 ms).

## Open Compiler Optimization Opportunities

Because `bench/slam/run.aln` measures end-to-end process wall time including runtime initialization, the remaining ~1.5-2.0 ms gap on `ukf` and `pf` comes from fixed ELF startup cost plus per-call `pwf` writability checks on small private `def-` filter helpers rather than algorithmic overhead.
