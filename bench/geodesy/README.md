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

## Verified Results & Active WIP (`results.json`, CPU 96, 5 Rounds)

- **`inverse` (`Active WIP` vs C/Rust):** Alien `64.22 ms` beats Go `66.66 ms`, Node `167.02 ms`, and Python `3,373.74 ms`, while trailing C `57.42 ms` (`1.12x`) and Rust `58.48 ms` (`1.10x`).
- **`utm` (`Active WIP` vs C):** Alien `200.59 ms` beats Go `218.07 ms`, Rust `220.82 ms`, Node `315.55 ms`, and Python `3,614.03 ms`, within `1.0%` of C `198.63 ms`.
- **`ecef` (`Active WIP` vs C/Rust/Go):** Alien `71.29 ms` beats Node `132.86 ms` and Python `649.90 ms`, while trailing C `54.46 ms`, Rust `54.81 ms`, and Go `57.54 ms`. Remaining gaps across all three workloads trace to pure-Lisp transcendental calls (`sin`/`cos`/`atan2`/`sincos`) vs glibc libm and hardware FMA3 contraction (`Active WIP`).
