# Six-Language Sparse Direct & Spectral Benchmark

Head-to-head single-core pinned (`taskset -c`) comparison of pure Alien (`sparse_amd`, `sparse_direct`, `sparse_eigen`) against C11 (`-O3 -march=native`), Rust (`-C opt-level=3 -C target-cpu=native`), Go, Node.js (V8 typed arrays), and Python (NumPy/SciPy SuperLU + ARPACK).

## Fairness and Methodology

- **Matched reductions:** Alien's `f64-vec-dot` uses a 16-accumulator SIMD reduction (`rt_w1d_f64_dot_chunk`). Both `baseline.c` and `baseline.rs` use the exact same 16-accumulator `vdot` reduction (allowing GCC and LLVM to vectorize without `-ffast-math`), and `baseline.go` and `baseline.js` use 8-accumulator `vdot` reductions.
- **In-process compute timing:** Every arm starts its monotonic clock inside the process after interpreter startup and module imports (`import numpy, scipy` in Python; V8 startup in Node; ELF startup in native arms), timing matrix assembly, factorization/solve, and checksum folding. Process wall-clock medians (`wall_ms`) are recorded alongside `compute_ms` in [`results.json`](results.json).
- **Wrapper bypass:** `run.aln` resolves `process.execPath` for Node and `sys.executable` for Python to avoid wrapper overhead.
- **Exact checksum parity:** Every arm must produce the identical 31-bit quantized checksum (`1e6` scale) on every workload and every round.
- **Multi-RHS Cholesky algorithm note (`chol64`):** `alien_arm.aln` calls Alien's general-purpose `sparse_direct/sparse-chol-factor` (left-looking supernodal SIMD Cholesky) and `sparse_direct/sparse-chol-solve-multi` (blocked supernodal multi-RHS triangular solve, bit-exact with single-RHS `sparse-chol-solve`), while the C, Rust, Go, and Node baselines use up-looking Cholesky and solve the 20 RHS vectors sequentially. Every arm validates identical 31-bit quantized checksums (`738756502`) across all 81,920 solution entries.

## Workloads

1. **`chol64`**: AMD fill-reducing ordering + symbolic elimination tree and column counts + up-looking sparse Cholesky factorization + 20 multi-RHS solves on a `64 x 64` (4,096-node, 20,224-nnz) 2D 5-point Dirichlet Laplacian (AMD reduces `nnz(L)` 4.00x from 262,207 to 65,548). Checksum folds all 81,920 solution entries quantized at `1e6`.
2. **`eig10k`**: Thick-Restart Lanczos top-6 `'la` eigenpairs of a `100 x 100` (10,000-node, 49,600-nnz) 2D 5-point Dirichlet Laplacian (including both multiplicity-2 degenerate pairs), `ncv=34`, tolerance `1e-11`. Checksum folds all 6 sorted eigenvalues quantized at `1e6`.
3. **`svds2k`**: Truncated top-6 SVD of a deterministic `2,000 x 1,000` sparse matrix (40,000 COO entries, seed `12345`) via Thick-Restart Golub-Kahan-Lanczos bidiagonalization without forming dense `A^T A`, `ncv=34`, tolerance `1e-11`. Checksum folds all 6 sorted singular values quantized at `1e6`.

## Results (7 Rotated Pinned Rounds After Warmup, from [`results.json`](results.json))

Recorded on an x86-64 EPYC host pinned to CPU 148 (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `GOMAXPROCS=1`; `c_sanitizer_pass: true` ASan+UBSan+LSan clean across all 3 workloads in `results.json`; note that this suite's JSON schema omits `tool_versions` and per-sample arrays, recording medians only; the run invoked GCC 15.2.1 `-O3 -march=native` and Clang 21.1.0 for sanitizers; **1.09x** [`1.091x`] equal-suite geomean vs best native). Median **in-process compute time (ms)** (excluding process startup and `import numpy, scipy`):

- **`chol64` (Active WIP vs C; beats Rust, Go, Python/SciPy, Node V8):**
  - **Alien -O2 (ms):** 5.88 (`+8.7%` vs C `5.41 ms`, **1.07x** Rust, **1.43x** Go, **3.71x** Python/SciPy, **16.54x** Node V8)
  - **C -O3 (ms):** 5.41
  - **Rust -O3 (ms):** 6.32
  - **Go (ms):** 8.39
  - **Node V8 (ms):** 97.19
  - **Python/SciPy (ms):** 21.81
  - **Quantized Checksum:** `738756502`
- **`eig10k` (`#1` overall):**
  - **Alien -O2 (ms):** **128.10** (**1.28x** C, **1.58x** Rust, **2.23x** Python/SciPy, **3.26x** Go, **7.05x** Node V8)
  - **C -O3 (ms):** 163.57
  - **Rust -O3 (ms):** 202.98
  - **Go (ms):** 418.12
  - **Node V8 (ms):** 903.19
  - **Python/SciPy (ms):** 286.05
  - **Quantized Checksum:** `423189333`
- **`svds2k` (`#1` overall):**
  - **Alien -O2 (ms):** **15.73** (**1.11x** C, **1.38x** Rust, **2.63x** Go, **3.62x** Python/SciPy, **12.01x** Node V8)
  - **C -O3 (ms):** 17.39
  - **Rust -O3 (ms):** 21.67
  - **Go (ms):** 41.45
  - **Node V8 (ms):** 188.87
  - **Python/SciPy (ms):** 56.97
  - **Quantized Checksum:** `773046999`

Notes:
- All 6 arms matched the exact quantized checksum on every workload and every round (`738756502`, `423189333`, `773046999`), and C ASan+UBSan+LSan passed on all 3 workloads.
- Reorthogonalization algorithm note: Alien's `sparse_eigen` uses Classical Gram-Schmidt with Daniel-Gragg-Kaufman-Stewart selective second pass (CGS2, with 4-way fused 256-bit AVX2 `axpy4-loop` and 4x4 cache-blocked thick-restart Ritz updates) and Gram/Householder+QL SVD pre-rotation before one-sided Jacobi, while the C/Rust/Go/Node baselines use Modified Gram-Schmidt with DGKS (MGS-DGKS) and plain one-sided Jacobi; both enforce full `O(eps)` orthogonality and converge to identical eigenvalues and singular values.
- Pure Alien (`--caps none --strict-types` libraries) ranks `#1` overall on `eig10k` and `svds2k`, trails C `-O3` on `chol64` (`5.88` vs `5.41 ms`, `+8.7%` Active WIP; beats Rust by `1.07x`), and outperforms Python/SciPy (SuperLU + Fortran ARPACK) by `2.23x-3.71x` and Node V8 by `7.05x-16.54x`.

## Reproduction

```bash
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=88 ALIEN_BENCH_ROUNDS=5 ./bench/sparse_direct/run.aln --out-json bench/sparse_direct/results.json
```

Override tool paths with `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.
