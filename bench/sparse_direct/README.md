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

## Results (7 Rotated Pinned Rounds After Warmup, from [`results.json`](results.json))

Recorded on an x86-64 EPYC host pinned to CPU 0 (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `GOMAXPROCS=1`; `c_sanitizer_pass: false` in the checked-in `results.json` capture where the sanitizer runtime was skipped). Median **in-process compute time (ms)** (excluding process startup and `import numpy, scipy`):

- **`chol64` (Active WIP vs C; near-ties Rust, beats Go, Python/SciPy, Node V8):**
  - **Alien -O2 (ms):** 7.40 (near-tie with Rust `7.44 ms` [`1.006x`, median-only capture], **1.28x** Go, **3.42x** Python/SciPy; trails C `6.35 ms`, `1.17x`)
  - **C -O3 (ms):** 6.35
  - **Rust -O3 (ms):** 7.44
  - **Go (ms):** 9.50
  - **Node V8 (ms):** 121.53
  - **Python/SciPy (ms):** 25.33
  - **Quantized Checksum:** `738756502`
- **`eig10k` (#1 overall):**
  - **Alien -O2 (ms):** 161.02 (**1.13x** C, **1.32x** Rust, **1.85x** Python/SciPy, **2.99x** Go, **6.34x** Node V8)
  - **C -O3 (ms):** 182.12
  - **Rust -O3 (ms):** 213.18
  - **Go (ms):** 481.28
  - **Node V8 (ms):** 1020.93
  - **Python/SciPy (ms):** 298.59
  - **Quantized Checksum:** `423189333`
- **`svds2k` (#1 overall):**
  - **Alien -O2 (ms):** 17.41 (**1.20x** C, **1.41x** Rust, **2.72x** Go, **3.82x** Python/SciPy, **12.43x** Node V8)
  - **C -O3 (ms):** 20.83
  - **Rust -O3 (ms):** 24.59
  - **Go (ms):** 47.39
  - **Node V8 (ms):** 216.44
  - **Python/SciPy (ms):** 66.60
  - **Quantized Checksum:** `773046999`

Notes:
- All 6 arms matched the exact quantized checksum on every workload and every round (`738756502`, `423189333`, `773046999`).
- Reorthogonalization algorithm note: Alien's `sparse_eigen` uses Classical Gram-Schmidt with Daniel-Gragg-Kaufman-Stewart selective second pass (CGS2, with 4-way fused 256-bit AVX2 `axpy4-loop` and 4x4 cache-blocked thick-restart Ritz updates) and Gram/Householder+QL SVD pre-rotation before one-sided Jacobi, while the C/Rust/Go/Node baselines use Modified Gram-Schmidt with DGKS (MGS-DGKS) and plain one-sided Jacobi; both enforce full `O(eps)` orthogonality and converge to identical eigenvalues and singular values.
- Pure Alien (`--caps none --strict-types` libraries) ranks `#1` overall on `eig10k` and `svds2k`, beats Rust on `eig10k` and `svds2k` while near-tying Rust on `chol64` (`7.40` vs `7.44 ms`), and outperforms Python/SciPy (SuperLU + Fortran ARPACK) by `1.85x-3.82x` and Node V8 by `6.34x-16.43x`.
- Open Compiler Optimization Opportunities (Active WIP): on `chol64` (`1.17x` of C), the remaining gap stems from per-lane indirect index bounds checks in AMD graph elimination and up-looking sparse Cholesky scatter/gather loops where index ranges are invariant from validated matrix metadata.

## Reproduction

```bash
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=88 ALIEN_BENCH_ROUNDS=5 ./bench/sparse_direct/run.aln --out-json bench/sparse_direct/results.json
```

Override tool paths with `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.
