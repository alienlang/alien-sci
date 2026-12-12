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

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 32, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms):

- **`ukf` (Active WIP vs C/Rust/Go):** Alien `-O2` 6.18 ms (C 4.53 ms, Rust 5.03 ms, Go 5.82 ms, Python 131.28 ms, Node 326.23 ms).
- **`pf` (Active WIP vs C/Rust):** Alien `-O2` 22.16 ms (beats Go 26.73 ms, Python 226.43 ms, Node 349.25 ms; trails Rust 20.13 ms, C 20.55 ms).
- **`graph`:** Alien `-O2` 44.35 ms (`#1`; Rust 45.75 ms, C 46.24 ms, Go 138.81 ms, Python 317.48 ms, Node 511.39 ms).

## Open Compiler Optimization Opportunities (Active WIP)

- **`ukf` and `pf` (Active WIP):** `lib/slam_filter.aln` uses bit-pattern `+0.0` checks in `sym-fin-row`, direct sigma-slab reads in `ukf-correct-im`, cached draws in `resample-2d-cached`, and 4x-unrolled `uniform-prior?` while preserving bit-exact IEEE SHA-256 parity. Measured end-to-end medians (`6.18 ms` / `22.16 ms`) remain essentially flat vs prior baselines because wall time is dominated by cross-module `ml.math_pure/sin` calls in `move-batch-loop`, inter-procedural `pwf` checks across private `def-` helpers, and standalone process startup overhead.
