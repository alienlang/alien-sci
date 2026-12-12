# Adaptive Numerical Integration and N-Dimensional Cubature Benchmark

Reproduce the six-language comparison from the repository root after building the Alien toolchain:

```sh
PATH="$PWD/build:$PATH" ./bench/quad_nd/run.aln /tmp 0 3
```

Pass an idle CPU index in place of `0` and an optional round count (`1..15`, default `3`). The runner creates a fresh scratch subdirectory, validates the C arm under AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer, verifies all three quantized FNV-1a checksums across all six languages, and writes [`results.json`](results.json). Set `QUAD_CC`, `QUAD_SAN_CC`, `QUAD_RUSTC`, `QUAD_GO`, `QUAD_NODE`, or `QUAD_PYTHON` to choose local executables.

## Workloads

- **1D Adaptive `QAGS` + Wynn Epsilon Batch (`qags_500`)**: 500 integrals at `atol = rtol = 1e-11` (`max_subdiv = 200`), split evenly across algebraic endpoint singularities (`x^-alpha * exp(-beta*x)`), peaked oscillatory integrals (`cos(omega*x) / (1 + c*(x - p)^2)`), and doubly-infinite `QAGI` Gaussian-cosine transforms. All six arms run the identical G10-K21 panel, double-ended max-error heap, and Wynn epsilon `dqelg` extrapolation table.
- **High-Frequency Oscillatory `QAWO` (`qawo_200`)**: 200 integrals across `omega = 100..50,000` (alternating `cos` and `sin`) over peaked smooth integrands `exp(-a*x) / (1 + b*(x - 0.6)^2)` on `[0, 1.5]` at `atol = rtol = 1e-11`. All six arms run the identical 25-point Chebyshev-Lobatto DCT-I, forward/dual-anchor tridiagonal modified moments, and adaptive max-heap subdivision.
- **3D and 4D Genz-Malik `HCubature` (`hcubature_3d4d`)**: Six multi-dimensional integrals at `atol = rtol = 1e-8` (3D and 4D Genz Product-Peak, Genz Corner-Peak, and anisotropic Gaussian). All six arms run the identical Genz-Malik (1980) degree-7/5 embedded cubature rule with Gray-code corner traversal, 4th-difference axis selection, and flat max-error box heap.

## Matched Flags and Parity

- **Alien**: `-O2 --strict-types --caps io` calling `quad_gk`, `quad_osc`, and `quad_cubature` directly.
- **C**: `-std=c11 -O3 -march=native -ffp-contract=fast` (plus ASan+UBSan+LSan pass at `-O1 -g`).
- **Rust**: `--edition=2021 -C opt-level=3 -C target-cpu=native`.
- **Go**: `GOAMD64=v3` (`GOMAXPROCS=1`).
- **Node (warmed)**: V8 JIT warmed before timing, flat `Float64Array` workspaces.
- **Python/NumPy**: contiguous `numpy.ndarray` rule evaluations and workspaces (`OPENBLAS_NUM_THREADS=1`).

Every arm runs on one pinned CPU with compilation and checksum computation excluded from timings. Output agreement is enforced via 32-bit FNV-1a over every result rounded to the nearest `2^-20` (`2881116386`, `224762120`, `922268640`). Tighter `< 1e-12` / `< 1e-8` analytical and SciPy reference oracles plus bit-exact SHA-256 cross-target parity run in `./tests/run_pkg_test.aln quad_nd`.

<details>
<summary>Recorded median timings from results.json (milliseconds, single pinned CPU 88, 5 rounds)</summary>

- **Alien (`-O2`):**
  - **`qags_500`:** 5.29 ms
  - **`qawo_200`:** 0.89 ms
  - **`hcubature_3d4d`:** 7.22 ms
- **C (`gcc 15.2.1 -O3`):**
  - **`qags_500`:** 3.38 ms
  - **`qawo_200`:** 0.97 ms
  - **`hcubature_3d4d`:** 9.83 ms
- **Rust (`-O3`):**
  - **`qags_500`:** 3.21 ms
  - **`qawo_200`:** 1.13 ms
  - **`hcubature_3d4d`:** 13.23 ms
- **Go (`GOAMD64=v3`):**
  - **`qags_500`:** 8.78 ms
  - **`qawo_200`:** 1.83 ms
  - **`hcubature_3d4d`:** 12.67 ms
- **Node (warmed):**
  - **`qags_500`:** 9.09 ms
  - **`qawo_200`:** 3.24 ms
  - **`hcubature_3d4d`:** 25.82 ms
- **Python/NumPy:**
  - **`qags_500`:** 98.64 ms
  - **`qawo_200`:** 28.98 ms
  - **`hcubature_3d4d`:** 742.57 ms

</details>
