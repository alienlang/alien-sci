# Structural mechanics benchmark

From the repository root, after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/struct_frame/run.aln --out-json bench/struct_frame/results.json
```

The runner requires GCC, Clang with the sanitizer runtimes, Rust, Go, Node, Python with NumPy/SciPy, `taskset` and `uptime`. Use `ALIEN_GCC`, `ALIEN_CLANG`, `ALIEN_NODE_BIN` and `ALIEN_PYTHON_BIN` to select particular installations, and `ALIEN_BENCH_CPU` to choose an allowed CPU (default 0). It records five interleaved trials per workload unless `ALIEN_BENCH_ROUNDS` is set. It times work inside each process, after warmup. It does not time compilation, interpreter launch or output hashing. A sub-millisecond Node result requires at least 512 warmup calls.

- **Static:** three bays in each horizontal direction and four node levels, for 64 nodes, 144 axis-aligned unit members and 384 global DOFs. All arms assemble stiffness and uniform member loads, eliminate 96 fixed DOFs, solve the free system by Cholesky and recover reactions and local end forces.
- **Modal:** a 20-element staircase with 120 free DOFs. Assemble EB stiffness and consistent mass with rotary inertia, check elastic definiteness by Cholesky, form the mass-Cholesky congruence, reduce to symmetric tridiagonal form by Householder, and backtransform the full eigenbasis. All arms use closed-form EB consistent mass and exact signed-permutation rotations on this fixture. The tridiagonal algorithms differ: Alien uses DSTERF eigenvalues and certified DSTEIN inverse iteration with a TQL2 fallback; C, Rust, Go, and Node use TQL2; NumPy/SciPy uses LAPACK DSYEV (QR/QL). Report frequencies and directional effective mass fractions.
- **Dynamic:** 500 average-acceleration Newmark updates on the same free system. The timed region includes Rayleigh damping, equilibrium acceleration and Cholesky factorizations of mass and effective stiffness. The deterministic earthquake input is prepared before timing. All three full histories are retained.

All six programs must agree on a 32-bit checksum of the entire quantized result for each workload. The separately compiled Clang C11 arm must agree as well and produce no ASan, UBSan or LSan diagnostics. The native scalar ports use unit-stride Cholesky solves with transposed factors and four independent binary64 dot accumulators. Alien uses its native packed-vector dot kernel; NumPy/SciPy uses single-threaded BLAS/LAPACK. Exact operation order and FMA contraction need not match across languages. See [the measured results](results.json) for compiler flags, medians, individual samples and load before and after the run.

## Latest Verified Results (`results.json`, CPU 97, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 / SciPy 1.18.1, Clang 21.1.0 C ASan+UBSan+LSan Clean)

Alien sweeps **3/3 (`100%`) `#1` overall** across all six languages (all compiled & Python arms `med/min <= 1.082`, max Alien `1.024`; Node `static` `med/min = 1.284` without affecting rankings; `3.58x` equal-suite geomean vs best native):

- **Static (`static`, `#1` overall):** Alien **0.51 ms** (**4.26x** faster than Rust `2.18 ms`, **5.70x** Go `2.91 ms`, **6.49x** C `3.32 ms`, **11.34x** Node `5.79 ms`, **24.60x** Python/NumPy `12.56 ms`).
- **Modal (`modal`, `#1` overall):** Alien **1.82 ms** (**2.23x** faster than Rust `4.06 ms`, **2.57x** C `4.66 ms`, **2.67x** Python/SciPy `4.85 ms`, **3.35x** Go `6.08 ms`, **5.84x** Node `10.60 ms`).
- **Dynamic (`dynamic`, `#1` overall):** Alien **1.67 ms** (**4.84x** faster than Rust `8.07 ms`, **6.22x** Go `10.37 ms`, **7.06x** C `11.78 ms`, **11.05x** Python/NumPy `18.43 ms`, **13.58x** Node `22.66 ms`).
