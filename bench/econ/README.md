# Econometrics benchmark

Run from the repository root with `build/` on `PATH`:

```sh
./bench/econ/run.aln 5 0 2 3
```

Arguments are rounds, an allowed CPU, fits per timed sample, and warm-up fits per process. The runner rotates arm order, pins each process to the same CPU, excludes compilation, startup and fixture generation, and runs BLAS with one thread. If needed, set `ALIEN_PYTHON_BIN` to an interpreter with NumPy or `SAN_CC` to a compiler with ASan/UBSan/LSan. Optional executable overrides are documented in the runner. The C arm uses `-O3 -march=native -ffp-contract=fast`, Rust uses `opt-level=3` and `target-cpu=native`, Go uses `GOAMD64=v3`, and Alien uses `-O2`. All six work with packed double-precision arrays; NumPy calls LAPACK and BLAS, while the other baselines implement their own kernels. Inputs, estimators, variance corrections, and IRLS convergence rules agree, but loop order, library validation, and packing costs differ. The C, Rust, Go, and Node arms form `A'B` directly from packed rows and compute one triangle of each symmetric score cross-product, without a redundant tall transpose.

- **Panel**: 100,000 observations, 500 units, 200 periods, 10 columns. Alternating weighted-by-count group demeaning, thin Householder least squares and one-way unit-cluster CR1 covariance. The fixture is connected; the reference arms can use its known absorbed rank of 699.
- **IV**: 100,000 observations, 10 regressors and 14 instruments. Shared thin Householder instrument basis, 2SLS, then Cholesky-whitened two-step GMM, with HC0 covariance for both, classical partial F diagnostics, Sargan and Hansen J statistics.
- **AIPW**: 100,000 observations, 10 covariates. Ridge logistic Newton/IRLS, probability clipping and AIPW with supplied outcome predictions and sample influence variance.

The [machine-readable timings](results.json) include every sample and host load before and after. The runner compares exact quantized checksums across arms and rounds. The checksum covers coefficient and covariance entries, IV F and J statistics, and the AIPW estimate and SE. It rounds coefficients and test statistics to `1e-7` (first-stage F to `1e-5`) and covariance entries and AIPW SE to `1e-9`. The checksums are cross-language regression checks, not substitutes for the analytical oracles.

## Latest Verified Results (`results.json`, CPU 50, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.093` (max Alien `1.034`), exact 6-language checksum parity (`120677068`, `1810652812`, `365836613`), `1.88x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`panel` (`#1` overall):** Alien **28.33 ms** (**1.99x** vs Rust `56.30 ms`, **2.30x** C `65.19 ms`, **2.58x** Go `73.07 ms`, **3.14x** NumPy `89.06 ms`, **4.79x** Node `135.76 ms`).
- **`iv` (`#1` overall):** Alien **51.08 ms** (**1.56x** vs NumPy `79.84 ms`, **1.99x** C `101.70 ms`, **2.20x** Rust `112.25 ms`, **2.66x** Go `135.89 ms`, **5.48x** Node `279.82 ms`).
- **`aipw` (`#1` overall):** Alien **24.09 ms** (**1.21x** vs NumPy `29.21 ms`, **1.67x** C `40.31 ms`, **1.98x** Rust `47.60 ms`, **2.86x** Go `68.95 ms`, **5.08x** Node `122.38 ms`).
