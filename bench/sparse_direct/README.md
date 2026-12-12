# Six-Language Sparse Direct & Spectral Benchmark

Head-to-head single-core pinned (`taskset -c`) comparison of pure Alien (`sparse_amd`, `sparse_direct`, `sparse_eigen`) against C11 (`-O3 -march=native`), Rust (`-C opt-level=3 -C target-cpu=native`), Go, Node.js (V8 typed arrays), and Python (NumPy/SciPy SuperLU + ARPACK).

## Fairness and Methodology

- **Matched reductions:** Alien's `f64-vec-dot` uses a 16-accumulator SIMD reduction (`rt_w1d_f64_dot_chunk`). Both `baseline.c` and `baseline.rs` use the exact same 16-accumulator `vdot` reduction (allowing GCC and LLVM to vectorize without `-ffast-math`), and `baseline.go` and `baseline.js` use 8-accumulator `vdot` reductions.
- **In-process compute timing:** Every arm starts its monotonic clock inside the process after interpreter startup and module imports (`import numpy, scipy` in Python; V8 startup in Node; ELF startup in native arms), timing matrix assembly, factorization/solve, and checksum folding. Process wall-clock medians (`wall_ms`) are recorded alongside `compute_ms` in [`results.json`](results.json).
- **Wrapper bypass:** `run.aln` resolves `process.execPath` for Node and `sys.executable` for Python to avoid wrapper overhead.
- **Exact checksum parity:** Every arm must produce the identical 31-bit quantized checksum (`1e6` scale) on every workload and every round.

## Workloads

1. **`chol64`**: AMD fill-reducing ordering + symbolic elimination tree and column counts + up-looking sparse Cholesky factorization + 20 multi-RHS solves on a `64 x 64` (4,096-node, 20,224-nnz) 2D 5-point Dirichlet Laplacian (AMD reduces `nnz(L)` 4.00x from 262,207 to 65,548). Checksum folds all 81,920 solution entries quantized at `1e6`.
2. **`eig10k`**: Thick-Restart Lanczos top-6 `'la` eigenpairs of a `100 x 100` (10,000-node, 49,600-nnz) 2D 5-point Dirichlet Laplacian (including both multiplicity-2 degenerate pairs), `ncv=34`, tolerance `1e-11`. Checksum folds all 6 sorted eigenvalues quantized at `1e6`.
3. **`svds2k`**: Truncated top-6 SVD of a deterministic `2,000 x 1,000` sparse matrix (40,000 COO entries, seed `12345`) via Thick-Restart Golub-Kahan-Lanczos bidiagonalization without forming dense `A^T A`, `ncv=34`, tolerance `1e-11`. Checksum folds all 6 sorted singular values quantized at `1e6`.

## Results (5 Rotated Pinned Rounds After Warmup, from [`results.json`](results.json))

Recorded on an x86-64 EPYC host pinned to CPU 88 (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `GOMAXPROCS=1`; GCC 15.2.1 `-O3 -march=native`). Median **in-process compute time (ms)** (excluding process startup and `import numpy, scipy`):

- **`chol64`:**
  - **Alien -O2 (ms):** 10.02
  - **C -O3 (ms):** 5.31
  - **Rust -O3 (ms):** 6.46
  - **Go (ms):** 8.44
  - **Node V8 (ms):** 100.97
  - **Python/SciPy (ms):** 21.62
  - **Quantized Checksum:** `738756502`
- **`eig10k`:**
  - **Alien -O2 (ms):** 157.92
  - **C -O3 (ms):** 164.39
  - **Rust -O3 (ms):** 187.94
  - **Go (ms):** 419.46
  - **Node V8 (ms):** 897.98
  - **Python/SciPy (ms):** 286.30
  - **Quantized Checksum:** `423189333`
- **`svds2k`:**
  - **Alien -O2 (ms):** 27.71
  - **C -O3 (ms):** 17.35
  - **Rust -O3 (ms):** 19.76
  - **Go (ms):** 40.93
  - **Node V8 (ms):** 180.07
  - **Python/SciPy (ms):** 55.78
  - **Quantized Checksum:** `773046999`

Notes:
- All 6 arms matched the exact quantized checksum on every workload and every round (`738756502`, `423189333`, `773046999`).
- `baseline.c` passed AddressSanitizer, LeakSanitizer, and UndefinedBehaviorSanitizer (`-fsanitize=address,undefined,leak`) on all 3 workloads with zero leaks and zero errors.
- Pure Alien (`--caps none --strict-types` libraries) ranks `#1` overall on `eig10k` (1.04x faster than C, 1.19x faster than Rust, 1.81x faster than Python/SciPy, 2.66x faster than Go, 5.69x faster than Node V8), and outperforms Python/SciPy (SuperLU + Fortran ARPACK) on all 3 workloads (2.16x on `chol64`, 1.81x on `eig10k`, 2.01x on `svds2k`) and Node V8 by 5.7x to 10.1x.
- Open Compiler Optimization Opportunities: on `chol64` (1.89x of C) and `svds2k` (1.60x of C), remaining gaps stem from per-lane indirect index bounds checks in random-access CSR SpMV, AMD graph elimination, and up-looking sparse Cholesky scatter/gather loops where index ranges are invariant from validated matrix metadata.

## Reproduction

```bash
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=88 ALIEN_BENCH_ROUNDS=5 ./bench/sparse_direct/run.aln --out-json bench/sparse_direct/results.json
```

Override tool paths with `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.
