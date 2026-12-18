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

## Reference Results (9 Interleaved Rounds, CPU 160, Pinned Core)

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 160, all 6 arms across all 3 workloads `med/min <= 1.120`, Alien `<= 1.081`, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms):

- **`graph` (`#1` overall):** Alien `-O2` **`41.92 ms`** beats C `-O3` `46.84 ms` (**1.12x**), Rust `-O` `48.87 ms` (**1.17x**), Go `138.67 ms` (**3.31x**), Node V8 `262.40 ms` (**6.26x**), and Python/NumPy `313.48 ms` (**7.48x**).
- **`pf` (`#1` overall):** Alien `-O2` **`18.43 ms`** beats Rust `-O` `20.08 ms` (**1.09x**), C `-O3` `20.49 ms` (**1.11x**), Go `26.15 ms` (**1.42x**), Node V8 `95.69 ms` (**5.19x**), and Python/NumPy `222.00 ms` (**12.05x**).
- **`ukf` (near-tie with Rust; `Active WIP (optimization in progress)` vs C):** Alien `-O2` **`4.41 ms`** beats Go `5.22 ms` (**1.18x**), Node V8 `83.90 ms` (**19.01x**), and Python/NumPy `129.04 ms` (**29.24x**), ties Rust `-O` (`4.43 ms`, `1.004x`), and trails C `-O3` `4.24 ms` (`1.04x`, `Active WIP`).

## Open Compiler Optimization Opportunities (Active WIP)

- **`ukf` (`Active WIP`):** Closing the remaining gap vs C `-O3` (`4.24 ms`) and pulling clear of Rust `-O` (`4.43 ms`) while preserving exact quantized SHA-256 transcript parity is actively targeted (`graph` and `pf` lead `#1`).
