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

## Latest Verified Results (`results.json`, CPU 38, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.041`, exact 6-language checksum parity (`607835515`, `538847646`, `799988431`), `5.26x` equal-suite geomean vs best native:

- **3/3 (`100%`) `#1` clean sweep across all six languages:**
  - **`rays` (50,000 rays):** Alien **7.63 ms** (**1.50x** vs C `11.49 ms`, **1.67x** vs Rust `12.74 ms`, **1.92x** vs Go `14.65 ms`, **2.22x** vs Node `16.93 ms`, **23.44x** vs Python/NumPy `178.90 ms`).
  - **`seas` (200 states):** Alien **6.80 ms** (**21.14x** vs Rust `143.79 ms`, **22.36x** vs C `152.03 ms`, **26.90x** vs Node `182.94 ms`, **28.72x** vs Go `195.28 ms`, **51.89x** vs Python/NumPy `352.86 ms`).
  - **`pile` (5,000 phases x 32 GL nodes):** Alien **0.463 ms** (**4.58x** vs Rust `2.118 ms`, **4.82x** vs C `2.231 ms`, **10.02x** vs Go `4.635 ms`, **11.59x** vs Python/NumPy `5.360 ms`, **18.63x** vs Node `8.617 ms`).
