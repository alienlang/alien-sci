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

- **Verified Results (3/3 `#1` across all 6 languages):** Latest CPU 130 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=off`, Clang 21.1.0 C ASan+UBSan+LSan clean on 3/3 workloads; all Alien arms `med/min <= 1.037`):
  - **`2d_rof` (`#1` across all 6 languages; `med/min = 1.009`):** Alien **`10.24 ms`** vs C `11.87 ms` (**1.16x** faster), Rust `26.65 ms` (**2.60x**), Go `52.70 ms` (**5.15x**), Node V8 `117.54 ms` (**11.48x**), and Python/NumPy `128.98 ms` (**12.60x**). The row-interleaved 5-plane fused 4-store SIMD PDHG kernel (`fused-dp-264` in `lib/prox_pdhg.aln`) flips `2d_rof` to `#1` over GCC 15.2.1 while preserving exact quantized fixed-point parity.
  - **`lasso` (`#1` across all 6 languages; `med/min = 1.014`):** Alien **`4.94 ms`** vs C `8.93 ms` (**1.81x** faster), Rust `9.34 ms` (**1.89x**), Go `10.99 ms` (**2.23x**), Node V8 `31.72 ms` (**6.42x**; Node V8 arm `med/min = 1.657`, `min = 19.14 ms`, rank unaffected at `3.88x` min), and Python/NumPy `70.85 ms` (**14.35x**).
  - **`1d_tv_simplex` (`#1` across all 6 languages; `med/min = 1.037`):** Alien **`24.37 ms`** vs Rust `44.22 ms` (**1.81x** faster), Go `46.23 ms` (**1.90x**), C `50.62 ms` (**2.08x**), Node V8 `77.27 ms` (**3.17x**), and Python/NumPy `1,582.18 ms` (**64.93x**).
- **Structured output:** Set `ALIEN_OUT_JSON=<path>` (or pass `--out-json <path>`) to emit schema-1 JSON timings, tool versions, sanitizer status, and quantized checksums to `bench/prox_opt/results.json`.
