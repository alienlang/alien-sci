# Time-series econometrics benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/tsa/run.aln
```

The driver needs Python 3.10+ with NumPy, GCC (the default timing compiler), a sanitizer-capable C compiler, Rust, Go, Node, `taskset`, `timeout` and `uptime`. Set `ALIEN_SANITIZER_CC=clang` if GCC has no installed sanitizer runtime. `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN` and `ALIEN_PYTHON_BIN` select different executables. `ALIEN_BENCH_CPU` must be in the process's affinity mask. `ALIEN_BENCH_ROUNDS` defaults to 3. Results are written to [`results.json`](results.json) only after all checks pass.

- **ARMA(2,1), T=4,000:** Jones parametrization, stationary Kronecker initialization and innovations Kalman filtering, then concentrated MLE over the AR and MA coordinates.
- **Student-t GJR-GARCH(1,1,1), T=5,000:** fixed 0.94-weighted backcast, stationary softmax/exp parametrization, and conditional likelihood maximization. Both MLE comparisons use dimension-adaptive Nelder-Mead, identical initial simplexes and stopping tolerances. They do not time robust standard-error estimation.
- **VAR(4), K=6, T=2,000:** thin column Householder QR, residual covariance, Cholesky-orthogonalized responses and FEVD for 40 steps. This workload does not include lag selection, eigenvalue diagnostics or Granger inference.

All six arms read the same contiguous binary64 fixtures before timing. The native arm calls the library Alien package APIs. The Python/NumPy reference uses contiguous arrays without delegating arithmetic to BLAS; [`emit.py`](emit.py) ports the same loops in [`baseline.py`](baseline.py) to standalone C, Rust, Go and Node programs. C is built with `-O3 -march=native -ffp-contract=fast`, Rust with `-C opt-level=3 -C target-cpu=native`, Go with `GOAMD64=v3`, and Alien with `-O2`. A separate C build runs each workload under ASan, UBSan and LSan.

Measurements exclude compilation, fixture generation, file loading and warmup (five complete workloads for Node, one for each other arm). Every round and sanitizer run must agree exactly after quantizing to `1e-4` and folding the initial and fitted likelihoods plus parameters, or all VAR output buffers. Each round rotates arm order on the same pinned CPU.

## Latest Verified Results (`results.json`, CPU 96, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All compiled and Python/NumPy arms `med/min <= 1.027` (max Alien `1.027`; Node `var` `1.476` disclosed), exact 6-language checksum parity (`2144064672`, `1389145882`, `1994623567`), `3.70x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`arma` (`#1` overall):** Alien **1.595 ms** (**6.89x** vs C `10.985 ms`, **7.03x** Rust `11.212 ms`, **8.99x** Node `14.348 ms`, **9.93x** Go `15.842 ms`, **587.41x** Python/NumPy `937.10 ms`).
- **`gjr` (`#1` overall):** Alien **23.99 ms** (**2.28x** vs C `54.70 ms`, **2.32x** Rust `55.74 ms`, **3.10x** Node `74.30 ms`, **3.27x** Go `78.54 ms`, **132.93x** Python/NumPy `3,188.76 ms`).
- **`var` (`#1` overall):** Alien **0.827 ms** (**3.22x** vs C `2.661 ms`, **3.25x** Rust `2.689 ms`, **4.59x** Go `3.792 ms`, **9.66x** Node `7.990 ms`, **1,068.43x** Python/NumPy `883.52 ms`).
