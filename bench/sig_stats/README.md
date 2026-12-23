# Statistical signal processing benchmark

From the repository root, build the tools and run:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/sig_stats/run.aln
```

The runner requires a C compiler, Rust, Go, Node, Python with NumPy, `taskset`, `uptime`, and the Alien tools. It discovers tools from `PATH`; `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_BIN` can name specific binaries. It does not download code or modify the checkout. It skips with a diagnostic if a prerequisite is unavailable; an unavailable sanitizer toolchain is reported separately from a passed timing run.

- **Spectral:**
  - **Identical numerical specification:** 7 length-1024 DPSS tapers at NW=4, followed by 127 complete length-1024 periodic Hann Welch frames, 50% overlap and constant detrending, from 65,536 samples
  - **Pinned checksum:** `1555104173`
- **AR / analytic:**
  - **Identical numerical specification:** Order-32 Burg and a Hilbert envelope on the same 65,536 signal samples
  - **Pinned checksum:** `1556180002`
- **FastICA:**
  - **Identical numerical specification:** Centering and SVD PCA whitening, deterministic DCT rows, exactly 25 symmetric `logcosh` iterations using polar decorrelation, then recovered sources and the original-coordinate unmixing matrix; 8,192 by 8 observations
  - **Pinned checksum:** `1664088`

Each arm generates the same input before timing. The timed interval includes workspace and plan setup, not compilation, fixture generation, process startup, output formatting, or checksum calculation. The runner pins all arms to one logical CPU, prints host load, and reports five-sample medians. V8 gets four untimed warm-up runs per process. C uses `-O3 -march=native -ffp-contract=off`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses its normal optimizing build; Alien uses `-O2 --strict-types`; NumPy is restricted to one BLAS thread. C, Rust, and Go use fixed-size native arrays; Node and NumPy use typed managed arrays and Alien uses packed vectors. FFT planning, SIMD and SVD implementations differ: scalar native/Node use radix-2 FFT and one-sided Jacobi SVD; Alien uses its packed FFT kernels and thin QR/Jacobi SVD; NumPy uses its FFT and LAPACK. This compares implementations of the same estimator workloads, not the same instructions or allocation strategy.

The runner verifies every reported checksum. Welch includes every one-sided bin and DPSS includes every concentration. Burg includes all coefficients, the innovation variance and every envelope sample. The ICA checksum uses the Amari index of the known gain matrix because sources can change sign or order. The [numerical oracle](../../tests/stdlib/stats/sig_stats_test.aln) separately checks full taper geometry, whitened covariance, and a one-to-one source assignment; the benchmark checksum is not a substitute for those tests.

The sanitizer arm is rebuilt separately with ASan, UBSan, leak detection, and no sanitizer recovery. All three commands must finish with the pinned checksums and no sanitizer diagnostics.

## Latest Verified Results (`results.json`, CPU 84, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

Compiled & NumPy arms `med/min <= 1.072` (max Alien `1.057`; Node `ica` `1.369` disclosed), exact 6-language checksum parity (`1555104173`, `1556180002`, `1664088`), `2.90x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`spectral` (`#1` overall):** Alien **4.44 ms** (**1.92x** vs C `8.54 ms`, **2.12x** Rust `9.42 ms`, **2.42x** Go `10.76 ms`, **2.78x** Node `12.33 ms`, **58.30x** Python/NumPy `258.75 ms`).
- **`ar` (`#1` overall):** Alien **6.43 ms** (**1.68x** vs Rust `10.78 ms`, **1.69x** C `10.89 ms`, **1.96x** Go `12.58 ms`, **2.36x** Node `15.20 ms`, **2.95x** Python/NumPy `18.99 ms`).
- **`ica` (`#1` overall):** Alien **6.65 ms** (**2.25x** vs Python/NumPy `14.98 ms`, **7.55x** C `50.19 ms`, **7.75x** Rust `51.56 ms`, **9.12x** Go `60.66 ms`, **15.65x** Node `104.07 ms`).
