# Nonlinear filtering and planar SLAM benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU_BASE=0 ./bench/slam/run.aln
```

The executable driver preflights each tool, compiles standalone Alien, C, Rust, and Go programs, and probes NumPy before starting the Python arm. Node and Python run their source directly. Set `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` to override tool discovery. The sanitizer compiler must have its ASan, LSan, and UBSan runtimes installed. `ALIEN_BENCH_ROUNDS` defaults to 7. Choose an available, otherwise idle logical CPU. Python BLAS and Go are restricted to one thread. All arms use the same CPU; arm order rotates by one position each round. The medians are end-to-end process wall time in milliseconds, including runtime startup and checksum formatting but excluding compilation. Uptime is recorded before and after measurement.

- **UKF:** 500 nonlinear predict/update steps in six state dimensions, using Merwe sigma points and two position observations. Checks every posterior mean lane and covariance diagonal. The references use a direct 2-by-2 gain solve or NumPy's solve; Alien uses Cholesky.
- **PF:** 200 steps over a deterministic 2,000-particle grid with noisy proposals, two range beacons, stabilized log weights, and seeded systematic resampling. Checks the final weighted mean, covariance, and effective sample size.
- **Graph:** 256 planar poses and 400 odometry/loop-closure factors with deterministic noise; up to ten LM attempts. All implementations use the same principal SE(2) residual, analytic additive Jacobians, fixed anchor, and strict cost acceptance. Alien uses canonical CSR and block-Jacobi PCG. NumPy uses COO-reduced sparse operations; the scalar references use edge-block matrix-vector products. The reference preconditioner is scalar Jacobi. Checks final chi-square and every one of the 768 pose lanes.

Checks compare the entire sequence of decimal integers obtained by rounding each sampled lane to a grid of `1e-5` (half ties away from zero). The table prints the SHA-256 of the common transcript. Any transcript disagreement fails the runner before it reports parity. This is distinct from the unrounded IEEE-bit parity in the experimental package test suite.
