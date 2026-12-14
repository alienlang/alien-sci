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

## Verified Results (`results.json`, CPU 8, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, C ASan+UBSan+LSan Pass)

Alien ranks **`#1` overall** on **2/3** workloads (all-arm worst `med/min <= 1.024`, exact quantized checksum parity):

- **`utm` (`#1` overall):** Alien **`126.69 ms`** beats C `201.58 ms` (**1.59x**), Go `220.35 ms` (**1.74x**), Rust `223.13 ms` (**1.76x**), Node `315.82 ms` (**2.49x**), and Python `3,302.59 ms` (**26.07x**) via exact double-angle Krueger series identities, unboxed module-private `atan2-k`, inline FMA `with-sincos-rad` / `sinh` / `asinh`, and specialized WGS-84 UTM fast paths in `lib/geo_proj.aln`.
- **`ecef` (`#1` overall):** Alien **`43.91 ms`** beats Rust `54.87 ms` (**1.25x**), C `55.07 ms` (**1.25x**), Go `58.79 ms` (**1.34x**), Node `128.66 ms` (**2.93x**), and Python `642.68 ms` (**14.64x**) via Fukushima Halley ECEF inversion in `lib/geo_ellipsoid.aln`.
- **`inverse` (`Active WIP` vs Rust/C):** Alien **`59.70 ms`** beats Go `67.58 ms` (**1.13x**), Node `175.22 ms` (**2.93x**), and Python `3,496.57 ms` (**58.57x**), while trailing Rust `57.52 ms` (`1.038x`) and C `58.51 ms` (`1.020x`, `Active WIP`).
