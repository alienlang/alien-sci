# Native geodesy benchmark

Run from the repository root after building `build/alien` and `build/alien-run`:

```sh
PATH="$PWD/build:$PATH" ALIEN_PYTHON_BIN=python3.12 ./bench/geodesy/run.aln --rounds 5
```

The runner requires Linux, taskset, Clang (or `CC`), Rust, Go, Node and CPython 3.12+. It downloads only the pinned, SHA-256-checked upstream artifacts in [`compare.py`](compare.py); use `--deps DIR` with those filenames for an offline run. Set `SAN_CC` to a C compiler with ASan, UBSan and LSan installed if the default `gcc` lacks the runtime. `--core N` pins all arms to the same allowed logical core. The runner writes [`results.json`](results.json) only after all six arms and all three sanitized C workloads agree.

- **`inverse`:**
  - **Input:** 50,000 WGS-84 inverse pairs, 6,250 near-antipodal
  - **Outputs included in checksum:** Distance, both azimuths, reduced length, both scales and segment area
- **`utm`:**
  - **Input:** 250,000 WGS-84 points, north and south, up to 30 degrees from the central meridian
  - **Outputs included in checksum:** Forward easting and northing, inverse latitude and longitude, convergence and scale in both directions
- **`ecef`:**
  - **Input:** 250,000 positions (deep interior to GEO altitude), plus a closed 10,000-vertex geodesic ring
  - **Outputs included in checksum:** Cartesian XYZ, inverse latitude, longitude and height, polygon area and perimeter

All arms process the same packed little-endian binary64 slices in the same order. Input generation, decoding, compiler startup and warmup are excluded from timing. Every arm warms on two disjoint 4,096-row prefixes; execution order rotates each round. Results are in-process elapsed times. Checksums are weighted sums quantized once after scanning, not bitwise cross-language equality or a substitute for the [independent numerical tests](../../tests/geodesy_test.aln).

The C, Rust, Go, JavaScript and Python inverse and polygon arms use their respective ports of the Karney algorithm. Their Krueger/Vermeille kernels come from the same [`kernels.py`](kernels.py) scalar source; the C, Rust, Go and JavaScript versions are emitted before timing, not interpreted by Python during the run. The Alien arm uses the checked library APIs and prepares its inverse solver once, as the baseline ports do. The benchmark compares the same mathematical algorithms, not identical floating-point evaluation order or allocation/validation overhead. Baseline dependencies are not used by the Alien library.

## Verified Results (`results.json`, CPU 128, 5 Rounds, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10, Clang 21.1.0 C ASan+UBSan+LSan Pass)

- **`utm` (`#1` overall):** Alien **`188.38 ms`** beats C `198.81 ms` (**1.06x** faster), Go `217.22 ms` (**1.15x** faster), Rust `221.32 ms` (**1.17x** faster), Node `303.52 ms` (**1.61x** faster), and Python `3,610.29 ms` (**19.16x** faster) via exact double-angle Krueger series identities, unboxed module-private `atan2-k`, inline FMA `with-sincos-rad` / `sinh` / `asinh`, and specialized WGS-84 UTM fast paths in `lib/geo_proj.aln` (exact checksum `85935949753`).
- **`inverse` (`Active WIP` vs C/Rust):** Alien `65.98 ms` beats Go `66.18 ms`, Node `162.20 ms`, and Python `3,377.69 ms`, while trailing C `57.42 ms` (`1.15x`) and Rust `58.74 ms` (`1.12x`).
- **`ecef` (`Active WIP` vs C/Rust/Go):** Alien `70.18 ms` beats Node `119.20 ms` and Python `651.59 ms`, while trailing C `54.55 ms`, Rust `54.72 ms`, and Go `57.73 ms`. Remaining gaps on `inverse` and `ecef` trace to pure-Lisp transcendental calls and boxed result structs vs glibc libm (`Active WIP`).
