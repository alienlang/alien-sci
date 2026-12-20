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

## Reference Results (7 Interleaved Rounds, CPU 68, Pinned Core)

Fresh runner-generated end-to-end process wall medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 68, compiled & Python arms `med/min <= 1.072` except Rust `ukf` `1.167` disclosed, max Alien `1.028`, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, exact SHA-256 transcript parity across all 6 arms, `1.20x` suite geomean vs best native, `2/3 #1` + 1 within-3% near-tie, 0 rows `> 3%` behind):

- **`graph` (`#1` overall):** Alien `-O2` **`29.84 ms`** beats C `-O3` `47.96 ms` (**1.61x**), Rust `-O` `50.07 ms` (**1.68x**), Go `140.70 ms` (**4.72x**), Node V8 `261.52 ms` (**8.76x**), and Python/NumPy `322.67 ms` (**10.81x**).
- **`pf` (`#1` overall):** Alien `-O2` **`19.68 ms`** beats Rust `-O` `21.57 ms` (**1.10x**), C `-O3` `21.79 ms` (**1.11x**), Go `27.78 ms` (**1.41x**), Node V8 `92.06 ms` (**4.68x**), and Python/NumPy `223.97 ms` (**11.38x**).
- **`ukf` (`+2.5%` near-tie vs C; beats Rust/Go/Node/Python):** Alien `-O2` **`6.12 ms`** beats Rust `-O` `6.24 ms` (**1.02x**), Go `7.21 ms` (**1.18x**), Node V8 `85.25 ms` (**13.93x**), and Python/NumPy `132.92 ms` (**21.72x**), sitting within `+2.5%` (`0.98x`) of C `-O3` `5.97 ms`.

## Open Compiler Optimization Opportunities

- **`ukf` (`+2.5%` near-tie vs C):** Flipping the remaining end-to-end startup-included `+2.5%` margin vs C `-O3` (`5.97 ms`) while preserving exact quantized SHA-256 transcript parity will complete a `3/3 #1` sweep (`graph` leads by `1.61x` and `pf` leads `#1`).
