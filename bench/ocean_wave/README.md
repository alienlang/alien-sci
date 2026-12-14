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

## Latest Verified Results (`results.json`, CPU 0, 5 Rounds, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

- **3/3 (`100%`) `#1` clean sweep across all six languages:**
  - **`rays` (50,000 rays):** Alien **11.20 ms** (**1.15x** vs C `12.85 ms`, **1.25x** vs Rust `14.04 ms`, **1.43x** vs Go `16.00 ms`, **1.68x** vs Node `18.78 ms`, **19.48x** vs Python/NumPy `218.30 ms`).
  - **`seas` (200 states):** Alien **115.29 ms** (**1.33x** vs Rust `153.08 ms`, **1.40x** vs C `161.90 ms`, **1.67x** vs Node `192.82 ms`, **1.70x** vs Go `196.46 ms`, **3.63x** vs Python/NumPy `418.12 ms`).
  - **`pile` (5,000 phases x 32 GL nodes):** Alien **1.24 ms** (**2.03x** vs Rust `2.53 ms`, **2.15x** vs C `2.67 ms`, **4.18x** vs Go `5.20 ms`, **5.51x** vs Python/NumPy `6.84 ms`, **8.76x** vs Node `10.88 ms`).
