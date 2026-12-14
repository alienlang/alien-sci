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

## Verified Results (`results.json`, CPU 112, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, C ASan+UBSan+LSan Pass)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (`med/min <= 1.15`, exact quantized checksum parity):

- **`inverse` (`#1` overall):** Alien **`39.41 ms`** beats Rust `57.61 ms` (**1.46x**), C `57.91 ms` (**1.47x**), Go `66.96 ms` (**1.70x**), Node `168.27 ms` (**4.27x**), and Python `3,444.50 ms` (**87.40x**) via 106-bit double-double `sincosd` in `lib/geo_geodesic.aln`.
- **`utm` (`#1` overall):** Alien **`115.07 ms`** beats C `199.45 ms` (**1.73x**), Go `217.87 ms` (**1.89x**), Rust `220.41 ms` (**1.92x**), Node `306.75 ms` (**2.67x**), and Python `3,308.54 ms` (**28.75x**) via exact double-angle Krueger series identities and specialized WGS-84 UTM fast paths in `lib/geo_proj.aln`.
- **`ecef` (`#1` overall):** Alien **`33.35 ms`** beats Rust `54.61 ms` (**1.64x**), C `54.62 ms` (**1.64x**), Go `58.10 ms` (**1.74x**), Node `122.57 ms` (**3.67x**), and Python `627.29 ms` (**18.81x**) via Fukushima Halley ECEF inversion in `lib/geo_ellipsoid.aln`.
