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
