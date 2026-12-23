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

All arms process the same packed little-endian binary64 slices in the same order. Input generation, decoding, compiler startup and warmup are excluded from timing. Every arm warms on two disjoint 4,096-row prefixes; execution order rotates each round. Results are in-process elapsed times. Checksums are weighted sums quantized once after scanning, not bitwise cross-language equality or a substitute for the [independent numerical tests](../../tests/stdlib/geo/geodesy_test.aln).

The C, Rust, Go, JavaScript and Python inverse and polygon arms use their respective ports of the Karney algorithm. Their Krueger/Vermeille kernels come from the same [`kernels.py`](kernels.py) scalar source; the C, Rust, Go and JavaScript versions are emitted before timing, not interpreted by Python during the run. The Alien arm uses the checked library APIs and prepares its inverse solver once, as the baseline ports do. The benchmark compares the same mathematical algorithms, not identical floating-point evaluation order or allocation/validation overhead. Baseline dependencies are not used by the Alien library.

## Verified Results (`results.json`, CPU 74, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (all 18 arms `med/min <= 1.024`, max Alien `1.017`, `1.68x` equal-suite geomean vs best native, exact quantized checksum parity):

- **`inverse` (`#1` overall):** Alien **`43.03 ms`** beats Rust `57.34 ms` (**1.33x**), C `57.66 ms` (**1.34x**), Go `66.62 ms` (**1.55x**), Node `165.89 ms` (**3.86x**), and Python `3,416.29 ms` (**79.40x**) via 106-bit double-double `sincosd` in `lib/geo_geodesic.aln`.
- **`utm` (`#1` overall):** Alien **`72.89 ms`** beats C `199.53 ms` (**2.74x**), Go `218.35 ms` (**3.00x**), Rust `219.88 ms` (**3.02x**), Node `304.77 ms` (**4.18x**), and Python `3,264.55 ms` (**44.79x**) via 5-term WGS-84 conformal Clenshaw and Complex Clenshaw Krueger in `lib/geo_proj.aln`.
- **`ecef` (`#1` overall):** Alien **`41.69 ms`** beats Rust `54.55 ms` (**1.31x**), C `54.69 ms` (**1.31x**), Go `58.02 ms` (**1.39x**), Node `121.30 ms` (**2.91x**), and Python `630.33 ms` (**15.12x**) via merged WGS-84 Halley ECEF inversion in `lib/geo_ellipsoid.aln`.
