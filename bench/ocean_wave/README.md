# Ocean wave mechanics benchmark

Run from the repository root after building `compiler tools`:

```sh
PATH="$PWD/build:$PATH" OCEAN_CPU=0 ./bench/ocean_wave/run.aln
```

The driver requires Linux `taskset`, `timeout` and `uptime`, GCC, Clang, Rust, Go, Node, and Python with NumPy. Select tools with `OCEAN_CC`, `OCEAN_CLANG`, `OCEAN_RUSTC`, `OCEAN_GO`, `OCEAN_NODE`, and `OCEAN_PYTHON`. Choose an available logical CPU with `OCEAN_CPU`; optionally set `OCEAN_ROUNDS` (default 5) or `OCEAN_RESULTS`. Each sample uses one pinned CPU and an in-process timer. Every arm makes a full untimed pass first. Node additionally warms the actual kernels with 500 shortened calls. The C11 sanitizer pass is separate from timing.

## Matched work

- `rays`: 50,000 coastward rays, each with two full-depth dispersion solves and a Snell/flux projection. The depth grid spans shallow through deep water; the checksum includes wavenumber, group speed, refracted height and angle.
- `seas`: 200 distinct sea states. Build normalized JONSWAP using composite GL16 in reciprocal frequency, integrate four moments over the same angular band using GL16 in log reciprocal frequency, and synthesize 128 times from 256 midpoint-frequency components per state. Component phases use the same unsigned 32-bit LCG. The checksum includes all four moments and every elevation, not just a final sample.
- `pile`: 5,000 phases of one fixed, current-free pile with nonzero drag and inertia. Evaluate 32 Gauss-Legendre depth nodes per phase and hash the two signed loads after scaling by `1e-5`.

Every baseline uses the same numerical algorithms, fixture constants and output order. Alien calls the checked public APIs; the reference arms use their own native binary64 math and NumPy batches the same quadrature and synthesis operations. The normalization and moment quadratures split at the JONSWAP peak; the moment rule also splits between the high-frequency tail and the peak shoulder. Each checked lane uses `trunc(10000*(lane+100)+0.5)` followed by a rolling hash modulo `1000000007`. The maximal intermediate stays below `2^53`, so the Node arm needs no `BigInt`.

[`results.json`](results.json) records exact quantized checksums, all measured samples, medians, compiler flags and the load snapshots. These are workload-specific timings, not a blanket comparison of the languages or their numerical libraries.

## Open Compiler Optimization Opportunities

- **`rays` (`14.62 ms` vs C `11.65 ms`, Rust `12.79 ms`)**: Cross-module inlining and scalar replacement (SROA) for `(r/Result OceanWave str)` returns would eliminate per-ray result and struct allocation overhead across the two dispersion calls and Snell projection.
- **`pile` (`3.03 ms` vs Rust `2.15 ms`, C `2.23 ms`)**: Straight-line SLP auto-vectorization of the 32-point Gauss-Legendre depth loop (4-wide AVX2 `exp` and drag/inertia lanes) would close the remaining gap to LLVM and GCC.
