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

## Reference Results (9 Interleaved Rounds, CPU 62, Pinned Core)

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 62, Alien worst `med/min = 1.118`; `graph` and `pf` all-arm worst `med/min <= 1.041`, while Active WIP `ukf` has all-arm worst `med/min = 1.206` on C and `1.161` on Go, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms):

- **`graph` (`#1` overall):** Alien `-O2` **`41.93 ms`** beats C `-O3` `46.38 ms` (**1.11x**), Rust `-O` `48.85 ms` (**1.16x**), Go `139.02 ms` (**3.32x**), Node V8 `260.37 ms` (**6.21x**), and Python/NumPy `313.52 ms` (**7.48x**).
- **`pf` (`#1` overall):** Alien `-O2` **`19.42 ms`** beats Rust `-O` `20.03 ms` (**1.03x**), C `-O3` `20.24 ms` (**1.04x**), Go `26.17 ms` (**1.35x**), Node V8 `95.73 ms` (**4.93x**), and Python/NumPy `219.40 ms` (**11.30x**).
- **`ukf` (`Active WIP (optimization in progress)` vs Rust/C):** Alien `-O2` **`4.43 ms`** beats Go `5.46 ms` (**1.23x**), Node V8 `81.68 ms` (**18.42x**), and Python/NumPy `127.00 ms` (**28.64x**), while trailing Rust `-O` `4.19 ms` (`1.058x`) and C `-O3` `4.32 ms` (`1.028x`, `Active WIP`).

## Open Compiler Optimization Opportunities (Active WIP)

- **`ukf` (`Active WIP`):** Closing the remaining gap vs Rust `-O` (`4.19 ms`) and C `-O3` (`4.32 ms`) while preserving exact quantized SHA-256 transcript parity is actively targeted (`graph` and `pf` lead `#1`).
