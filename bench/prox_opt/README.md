# Proximal optimization benchmark

Run from the repository root with `build/alien` and `build/alien-run` built:

```sh
PATH="$PWD/build:$PATH" ./bench/prox_opt/run.aln /tmp 0 5
```

The arguments are an existing scratch parent, a CPU in the process affinity mask, and the optional number of rounds (default 5). The runner creates a fresh subdirectory there. Choose a quiet CPU and keep its SMT sibling idle if possible. The runner reports `uptime` before and after each round. Select executable paths with `PROX_CC`, `PROX_SAN_CC`, `PROX_RUSTC`, `PROX_GO`, `PROX_NODE`, and `PROX_PYTHON`. Python requires NumPy; the C sanitizer compiler needs ASan, UBSan, and LSan runtimes.

- **256 × 256 isotropic ROF:**
  - **Algorithm and comparable controls:** 80 Chambolle-Pock sweeps, nonperiodic stencil, `tau=sigma=0.35`, `theta=1`, `lambda=0.13`, final gap
  - **Quantized FNV-1a:** 1687521014
- **256 × 128 LASSO:**
  - **Algorithm and comparable controls:** 120 FISTA sweeps, matrix-scale normalization, gradient restart, local quadratic backtracking, `lambda=0.01`, final fixed-point check
  - **Quantized FNV-1a:** 2030928660
- **262,144 lanes each:**
  - **Algorithm and comparable controls:** Condat direct 1D TV (`lambda=0.09`) and sorted Duchi simplex (mass `32768`, hole-sift heapsort, split water level and bounded mass correction)
  - **Quantized FNV-1a:** 2056755681

Every arm uses the same seeded binary64 fixtures, flat double buffers, and nearest-micro-unit signed lane quantization. The large arrays cannot literally reside on the stack in Alien, Node, or NumPy. The C, Rust, and Go LASSO kernels use fixed-size local arrays; the other arms use their usual packed buffers. Python uses NumPy stencil operations and ordered accumulation without BLAS, with scalar loops for the TV state machine and heapsort. Its final compensated diagnostics use `math.fsum`. The benchmark counts input construction, validation performed by the library API, the solve, and hashing, but not compilation or interpreter startup. V8 runs three untimed full warm-ups first.

The C timed arm uses `-O3 -march=native -ffp-contract=off`; Rust uses `-C opt-level=3 -C target-cpu=native`; Alien uses `-O2 --strict-types`. The C sanitizer arm is separate from the timing table. The test harness verifies raw binary64 parity separately; the benchmark compares exactly the quantized values, not exact float bits across languages.

- **Open Compiler Optimization Opportunity (`2D ROF`):** Alien trails GCC 15.2.1 `-O3 -march=native` on the 2D isotropic Chambolle-Pock dual projection because GCC auto-vectorizes the stencil and projection to 512-bit AVX-512 `%zmm` registers (8 `f64` lanes per instruction with masked `vcmpgtpd`), while Alien's x86-64 AIR-L loop vectorizer currently targets 256-bit AVX2 `%ymm` (4 `f64` lanes) and 128-bit SSE2 `maxpd` for floating-point max clamping.
- **Structured output:** Set `ALIEN_OUT_JSON=<path>` (or pass `--out-json <path>`) to emit schema-1 JSON timings, tool versions, sanitizer status, and quantized checksums to `bench/prox_opt/results.json`.
