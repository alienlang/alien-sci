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

Recorded on a 192-vCPU x86-64 EPYC host pinned to CPU 4 (`OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1`, `GOMAXPROCS=1`; host load average `39.25 -> 36.49` across 192 vCPUs). Table shows median **in-process compute time (ms)** (excluding process startup and `import numpy, scipy`):

- **`chol64`:**
  - **Alien -O2 (ms):** 14.11
  - **C -O3 (ms):** 4.71
  - **Rust -O3 (ms):** 5.14
  - **Go (ms):** 6.91
  - **Node V8 (ms):** 92.58
  - **Python/SciPy (ms):** 18.94
  - **Quantized Checksum:** `738756502`
- **`eig10k`:**
  - **Alien -O2 (ms):** 217.44
  - **C -O3 (ms):** 137.45
  - **Rust -O3 (ms):** 158.55
  - **Go (ms):** 303.29
  - **Node V8 (ms):** 742.12
  - **Python/SciPy (ms):** 258.60
  - **Quantized Checksum:** `423189333`
- **`svds2k`:**
  - **Alien -O2 (ms):** 32.26
  - **C -O3 (ms):** 15.68
  - **Rust -O3 (ms):** 16.30
  - **Go (ms):** 32.80
  - **Node V8 (ms):** 164.94
  - **Python/SciPy (ms):** 51.68
  - **Quantized Checksum:** `773046999`

Notes:
- All 6 arms matched the exact quantized checksum on every workload and every round (`738756502`, `423189333`, `773046999`).
- `baseline.c` passed AddressSanitizer, LeakSanitizer, and UndefinedBehaviorSanitizer (`-fsanitize=address,undefined,leak`) on all 3 workloads with zero leaks and zero errors.
- Pure Alien (`--caps none --strict-types` libraries) outperforms Python/SciPy (SuperLU + Fortran ARPACK, in-process with imports excluded) on all 3 workloads (1.34x on `chol64`, 1.19x on `eig10k`, 1.60x on `svds2k`), outperforms Node V8 by 3.4x to 6.6x, and outperforms Go on `eig10k` (1.39x) and `svds2k` (1.02x).
- Against C `-O3 -march=native` and Rust `-C opt-level=3` with matched 16-accumulator reductions, Alien is 1.58x of C and 1.37x of Rust on `eig10k` (primarily per-lane bounds checks during indirect CSR SpMV, plus Alien's true-residual verification running 1,089 matvecs vs C's 1,020 Ritz-only matvecs), 2.06x of C on `svds2k`, and 3.00x of C on `chol64` (bounds-checked indirect CSC scatter/gather).

## Reproduction

```bash
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=4 ALIEN_BENCH_ROUNDS=7 ./bench/sparse_direct/run.aln --out-json bench/sparse_direct/results.json
```

Override tool paths with `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.
