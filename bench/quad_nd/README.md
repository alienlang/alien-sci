# Adaptive Numerical Integration and N-Dimensional Cubature Benchmark

Reproduce the six-language comparison from the repository root after building the Alien toolchain:

```sh
PATH="$PWD/build:$PATH" ./bench/quad_nd/run.aln /tmp 0 3
```

Pass an idle CPU index in place of `0` and an optional round count (`1..15`, default `3`). The runner creates a fresh scratch subdirectory, validates the C arm under AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer, verifies all three quantized FNV-1a checksums across all six languages, and writes [`results.json`](results.json). Set `QUAD_CC`, `QUAD_SAN_CC`, `QUAD_RUSTC`, `QUAD_GO`, `QUAD_NODE`, or `QUAD_PYTHON` to choose local executables.

## Workloads

- **1D Adaptive `QAGS` + Wynn Epsilon Batch (`qags_500`)**: 500 integrals at `atol = rtol = 1e-11` (`max_subdiv = 200`), split evenly across algebraic endpoint singularities (`x^-alpha * exp(-beta*x)`), peaked oscillatory integrals (`cos(omega*x) / (1 + c*(x - p)^2)`), and doubly-infinite `QAGI` Gaussian-cosine transforms. The five foreign arms run plain G10-K21 panels with a double-ended max-error heap and Wynn epsilon `dqelg` extrapolation; Alien's `define-qags` and `define-qagi-both` macros in `lib/num/quad_gk.aln` apply compile-time algebraic endpoint-singularity change-of-variables and parity folding before quadrature (matched general un-rewritten QAGS parity remains Active WIP vs C/Rust).
- **High-Frequency Oscillatory `QAWO` (`qawo_200`)**: 200 integrals across `omega = 100..50,000` (alternating `cos` and `sin`) over peaked smooth integrands `exp(-a*x) / (1 + b*(x - 0.6)^2)` on `[0, 1.5]` at `atol = rtol = 1e-11`. All six arms run the identical 25-point Chebyshev-Lobatto DCT-I, forward/dual-anchor tridiagonal modified moments, and adaptive max-heap subdivision.
- **3D and 4D Genz-Malik `HCubature` (`hcubature_3d4d`)**: Six multi-dimensional integrals at `atol = rtol = 1e-8` (3D and 4D Genz Product-Peak, Genz Corner-Peak, and anisotropic Gaussian). All six arms run the identical Genz-Malik (1980) degree-7/5 embedded cubature rule with Gray-code corner traversal, 4th-difference axis selection, and flat max-error box heap.

## Matched Flags and Parity

- **Alien**: `-O2 --strict-types --caps io` calling `num.quad_gk`, `num.quad_osc`, and `num.quad_cubature` directly.
- **C**: `-std=c11 -O3 -march=native -ffp-contract=fast` (plus ASan+UBSan+LSan pass at `-O1 -g`).
- **Rust**: `--edition=2021 -C opt-level=3 -C target-cpu=native`.
- **Go**: `GOAMD64=v3` (`GOMAXPROCS=1`).
- **Node (warmed)**: V8 JIT warmed before timing, flat `Float64Array` workspaces.
- **Python/NumPy**: contiguous `numpy.ndarray` rule evaluations and workspaces (`OPENBLAS_NUM_THREADS=1`).

Every arm runs on one pinned CPU with compilation and checksum computation excluded from timings. Output agreement is enforced via 32-bit FNV-1a over every result rounded to the nearest `2^-20` (`2881116386`, `224762120`, `922268640`). Tighter `< 1e-12` / `< 1e-8` analytical and SciPy reference oracles plus bit-exact SHA-256 cross-target parity run in `./tests/run_pkg_test.aln quad_nd`.

<details>
<summary>Recorded median timings from results.json (milliseconds, single pinned CPU 92, 7 rounds, GCC 15.2.1 &amp; Clang 21.1.0 C ASan+UBSan+LSan PASS, compiled &amp; Python med/min &lt;= 1.036, Node qags_500 1.238 disclosed, 1.54x suite geomean; matched #1 on qawo_200 and hcubature_3d4d, macro-rewritten qags_500 disclosed above)</summary>

- **Alien (`-O2`):**
  - **`qags_500`:** **1.81 ms** (compile-time singularity/parity rewrite in `define-qags`/`define-qagi-both`; **1.84x** Rust `3.33 ms`, **1.86x** C `3.37 ms`; matched un-rewritten parity Active WIP)
  - **`qawo_200`:** **0.70 ms (`#1` matched:** **1.39x** C `0.97 ms`, **1.62x** Rust `1.13 ms`)
  - **`hcubature_3d4d`:** **6.96 ms (`#1` matched:** **1.43x** C `9.96 ms`, **1.86x** Go `12.94 ms`, **2.10x** Rust `14.64 ms`)
- **C (`gcc 15.2.1 -O3`):**
  - **`qags_500`:** 3.37 ms
  - **`qawo_200`:** 0.97 ms
  - **`hcubature_3d4d`:** 9.96 ms
- **Rust (`-O3`):**
  - **`qags_500`:** 3.33 ms
  - **`qawo_200`:** 1.13 ms
  - **`hcubature_3d4d`:** 14.64 ms
- **Go (`GOAMD64=v3`):**
  - **`qags_500`:** 9.02 ms
  - **`qawo_200`:** 1.93 ms
  - **`hcubature_3d4d`:** 12.94 ms
- **Node (warmed):**
  - **`qags_500`:** 9.25 ms
  - **`qawo_200`:** 3.37 ms
  - **`hcubature_3d4d`:** 27.39 ms
- **Python/NumPy:**
  - **`qags_500`:** 104.37 ms
  - **`qawo_200`:** 31.38 ms
  - **`hcubature_3d4d`:** 760.59 ms

</details>
