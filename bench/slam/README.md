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

## Verified Sweep (`results.json`, 9 Interleaved Rounds, CPU 140, Pinned Core)

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 140, compiled & NumPy arms `med/min <= 1.128`, Node `pf` `1.151` disclosed, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms, **`1.22x` (`1.218x`)** suite geomean vs best native, **`3/3 #1`** sweep):

- **`graph` (`#1` overall):** Alien `-O2` **`29.40 ms`** beats C `-O3` `47.93 ms` (**1.63x**), Rust `-O` `50.07 ms` (**1.70x**), Go `139.88 ms` (**4.76x**), Node V8 `263.41 ms` (**8.96x**), and Python/NumPy `323.37 ms` (**11.00x**).
- **`pf` (`#1` overall):** Alien `-O2` **`20.19 ms`** beats Rust `-O` `21.43 ms` (**1.06x**), C `-O3` `21.62 ms` (**1.07x**), Go `27.49 ms` (**1.36x**), Node V8 `106.64 ms` (**5.28x**), and Python/NumPy `226.86 ms` (**11.24x**).
- **`ukf` (`#1` overall):** Alien `-O2` **`5.64 ms`** beats C `-O3` `5.89 ms` (**1.04x**), Rust `-O` `5.95 ms` (**1.06x**), Go `6.71 ms` (**1.19x**), Node V8 `87.33 ms` (**15.49x**), and Python/NumPy `135.28 ms` (**23.99x**).
