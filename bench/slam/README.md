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

## Verified Sweep (`results.json`, 9 Interleaved Rounds, CPU 60, Pinned Core)

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 60, all Alien/C/Node/NumPy arms `med/min <= 1.150`, `ukf` Go `1.183` and Rust `1.187` disclosed, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 23.1.3 C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms, **`1.29x` (`1.290x`)** suite geomean vs best native, **`3/3 #1`** sweep):

- **`graph` (`#1` overall):** Alien `-O2` **`21.62 ms`** beats C `-O3` `41.58 ms` (**1.92x**), Rust `-O` `43.36 ms` (**2.01x**), Go `98.71 ms` (**4.57x**), Python/NumPy `270.71 ms` (**12.52x**), and Node V8 `529.31 ms` (**24.48x**).
- **`pf` (`#1` overall):** Alien `-O2` **`18.06 ms`** beats Rust `-O` `19.32 ms` (**1.07x**), C `-O3` `20.00 ms` (**1.11x**), Go `24.97 ms` (**1.38x**), Python/NumPy `201.89 ms` (**11.18x**), and Node V8 `376.32 ms` (**20.83x**).
- **`ukf` (`#1` overall):** Alien `-O2` **`5.62 ms`** beats Rust `-O` `5.86 ms` (**1.04x**), C `-O3` `5.93 ms` (**1.06x**), Go `6.71 ms` (**1.19x**), Python/NumPy `126.75 ms` (**22.56x**), and Node V8 `386.13 ms` (**68.74x**).
