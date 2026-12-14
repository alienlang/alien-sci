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

## Verified Results (`results.json`, CPU 149, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, C ASan+UBSan+LSan Pass)

Alien ranks **`#1` overall** on **2/3** workloads (`med/min <= 1.076`, exact quantized checksum parity):

- **`utm` (`#1` overall):** Alien **`128.34 ms`** beats C `199.37 ms` (**1.55x**), Go `218.02 ms` (**1.70x**), Rust `220.29 ms` (**1.72x**), Node `309.03 ms` (**2.41x**), and Python `3,319.87 ms` (**25.87x**) via exact double-angle Krueger series identities, unboxed module-private `atan2-k`, inline FMA `with-sincos-rad` / `sinh` / `asinh`, and specialized WGS-84 UTM fast paths in `lib/geo_proj.aln` (exact checksum `85935949753`).
- **`inverse` (`#1` overall):** Alien **`55.18 ms`** beats C `58.40 ms` (**1.06x**), Rust `60.07 ms` (**1.09x**), Go `69.69 ms` (**1.26x**), Node `175.50 ms` (**3.18x**), and Python `3,488.38 ms` (**63.21x**).
- **`ecef` (`Active WIP` vs C/Rust/Go):** Alien **`61.99 ms`** beats Node `123.99 ms` (**2.00x**) and Python `634.18 ms` (**10.23x**), while trailing C `54.82 ms` (`1.13x`), Rust `54.88 ms` (`1.13x`), and Go `58.77 ms` (`1.05x`). Remaining `ecef` headroom traces to pure-Lisp transcendental calls and boxed result structs vs glibc libm (`Active WIP`).
