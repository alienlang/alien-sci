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

## Reference Results (7 Interleaved Rounds, CPU 165, Pinned Core)

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 165, `med/min <= 1.125`, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms):

- **`graph` (`#1` overall):** Alien `-O2` **`44.65 ms`** beats C `-O3` `47.13 ms` (**1.06x**), Rust `-O` `49.79 ms` (**1.12x**), Go `140.77 ms` (**3.15x**), Node V8 `263.11 ms` (**5.89x**), and Python/NumPy `317.26 ms` (**7.11x**).
- **`pf` (`Active WIP` vs Rust/C):** Alien `-O2` **`20.42 ms`** beats Go `26.18 ms` (**1.28x**), Node V8 `94.92 ms` (**4.65x**), and Python/NumPy `221.72 ms` (**10.86x**), while trailing Rust `-O` `20.12 ms` by `1.5%` and C `-O3` `20.37 ms` by `0.2%` (`Active WIP`).
- **`ukf` (`Active WIP` vs C/Rust):** Alien `-O2` **`4.75 ms`** beats Go `5.52 ms` (**1.16x**), Node V8 `86.71 ms` (**18.26x**), and Python/NumPy `132.03 ms` (**27.80x**), while trailing C `-O3` `4.24 ms` (`1.12x`) and Rust `-O` `4.36 ms` (`1.09x`).

## Open Compiler Optimization Opportunities (Active WIP)

- **`pf` (`Active WIP`):** Particle filter update (`20.42 ms`) trails Rust `-O` (`20.12 ms`) by `1.5%` and C `-O3` (`20.37 ms`) by `0.2%`; remaining `~0.30 ms` gap is actively targeted alongside `ukf`.
- **`ukf` (`Active WIP`):** `lib/slam_filter.aln` uses packed sigma-slab reads and bit-pattern checks while preserving bit-exact IEEE SHA-256 parity; remaining `~0.51 ms` gap vs C `-O3` (`4.75` vs `4.24 ms`) is dominated by cross-module trig calls in `move-batch-loop` and standalone process startup overhead.
