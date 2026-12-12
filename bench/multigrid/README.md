# Multigrid benchmark

Run from the repository root after building Alien's compiler and tools:

```sh
PATH="$PWD/build:$PATH" ./bench/multigrid/run.aln --out-json multigrid-results.json
```

The runner pins all arms to the same logical CPU (`ALIEN_BENCH_CPU`, default 0), discards one warmup, rotates arm order, and reports the median of `ALIEN_BENCH_ROUNDS` measurements (default 5). Node also warms each workload three times in the measured process. It records uptime before and after the samples. Timings cover setup and solve; compiler/interpreter startup, fixture and manufactured RHS construction, and the solution checksum are excluded.

- **`gmg2`:**
  - **Grid:** 257 × 257 nodes, including Dirichlet values
  - **Tolerance:** `1e-10`
- **`amg2`:**
  - **Grid:** 128 × 128 free nodes, 10,000:1 diffusion jump
  - **Tolerance:** `1e-10`
- **`gmg3`:**
  - **Grid:** 33 × 33 × 33 nodes, including Dirichlet values
  - **Tolerance:** `1e-10`

The geometric arms use the same full-weighting/bilinear or trilinear transfers, rediscretized stencils, Dirichlet lifting, and two red-black sweeps before and after each coarse correction. They normalize the true residual by the norm of the lifted interior RHS. The algebraic arms use the same strength cutoff (`0.25`), deterministic incoming-degree C/F split and repair, direct interpolation, sparse Galerkin products, dense Cholesky cutoff (`32`), symmetric sweeps, and normalized PCG with true residual stopping on the rescaled solution. The scalar references specialize constant geometric weights; Python uses NumPy for vectorized stencil operations and Python row loops for sparse graph and smoother work. Alien also measures its public API validation; the other arms operate on the fixed, well-formed fixtures. This is a comparison of the same numerical workload, not of identical storage layouts or validation overhead.

The runner rejects disagreements in either step count or the FNV-1a fingerprint of **every** solution lane quantized to signed little-endian 32-bit micro-units. This is not a bitwise comparison of unquantized floating-point lanes. C's ASan/UBSan/LSan run is untimed and must have the same signature.

C uses `-O3 -march=native -ffp-contract=off`, Rust uses `-C opt-level=3 -C target-cpu=native`, Go builds with CGO disabled, and Alien uses `-O2`. Optional executable overrides: `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`. All six arms are needed for six-way parity; unavailable tools are reported rather than counted as passes.

## Current Results and Open Compiler Optimization Opportunities

Latest CPU-72 GCC 15.2.1 measurements (`results.json`, C ASan+UBSan+LSan pass):

- **`gmg2`:** Alien **9.66 ms** vs C 63.43 ms, Rust 74.24 ms, Go 89.48 ms, Python/NumPy 124.97 ms, Node 151.74 ms
- **`gmg3`:** Alien **7.88 ms** vs C 34.78 ms, Rust 39.32 ms, Go 48.95 ms, Python/NumPy 71.02 ms, Node 71.49 ms
- **`amg2`:** Alien **37.52 ms** vs C 24.36 ms, Rust 27.36 ms, Go 35.46 ms, Node 55.04 ms, Python/NumPy 974.27 ms

Baseline nuance on `gmg2` and `gmg3`:

- **Reference smoother indexing:** `baseline.c` `smooth()` currently loops over all grid points in four full passes with per-point integer `div`/`mod` coordinate recovery, whereas Alien's geometric red-black smoother walks interior rows directly with stride-2 indexing. The large `gmg2`/`gmg3` speedup over the current C baseline partly reflects that baseline loop structure rather than an unoptimized C hardware ceiling.

Open compiler optimization opportunities on `amg2`:

- **Multi-value `!` unique returns and struct-of-unique-arrays:** `spmm-b` accounts for ~17% of `amg2` runtime and spills arguments to TLS slots because Alien cannot yet return multiple `!` linear arrays or hold `!` fields inside a struct without splitting helper loops.
- **Indirect-indexed bounds-check elimination (BCE):** Coarse-level `gs-bwd-fused` and CSR gather loops still emit per-entry `i32-vec-ref` / `f64-vec-ref` bounds checks on `col[k] < n` despite CSR invariants already verified at setup.
