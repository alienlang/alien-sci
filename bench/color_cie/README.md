# Pure color science benchmark

From the repository root, after building the native tools:

```sh
PATH="$PWD/build:$PATH" ./bench/color_cie/run.aln /tmp 2 3
```

Replace `2` with a CPU in your affinity mask. The runner creates a private scratch
subdirectory and writes [results.json](results.json) only after all checks pass.
It uses GCC, Clang, Rust, Go, Node and Python with NumPy. Override particular
executables with `COLOR_CC`, `COLOR_SAN_CC`, `COLOR_RUSTC`, `COLOR_GO`,
`COLOR_NODE` or `COLOR_PYTHON`.

- **500,000 pairs:** decode two packed sRGB arrays, convert both to D65 Lab and
  calculate weighted CIEDE2000 (`kL=kC=kH=1`).
- **200,000 colors:** pack XYZ into CAM16-UCS, then invert to XYZ using the same
  D65 average-surround context. Both UCS and reconstructed XYZ are checked.
- **50,000 chromaticities:** solve nearest Planckian temperature and signed Duv
  over the same 81-node observer. The fixture includes positive and negative
  offsets from the locus, not just self-generated blackbody white points.

All arms consume one seeded little-endian binary64 fixture and use the same
scalar equations and solver. `kernels.py` defines the reference equations;
`emit.py` emits standalone C11, Rust, Go and JavaScript sources, with native
binary64 and fixed-width checksum arithmetic. The Python arm uses the same
scalar kernels with NumPy for fixture and output arrays rather than a different
vectorized algorithm. The Alien arm calls the public packed APIs. Its validation
and `Result` overhead is included. The comparison arms assume valid fixture rows.

Each arm reports elapsed kernel time, including local result allocation but
excluding fixture loading, quantization and hashing. The runner rotates arm
order across rounds and records uptime before and after each round. Node runs
640 small-batch warmup calls per workload before measurement; it does not use
BigInt. Each signed output lane is rounded to the nearest integer after scaling
and folded into a 32-bit FNV-1a checksum. The C11 ASan, UBSan and LSan build
must match all four hashes before timed rounds run.

Numerical references: Sharma, Wu & Dalal (2005), CIEDE2000 Table 1; Li et al.
(2017), CAM16 and CAM16-UCS; Ottosson (2020), Oklab; and Ohno (2014), CCT and
Duv. See the [library catalog](../../lib/README.md#color_cie-color_ciealn-color_cam16-color_cam16aln-and-color_spectral-color_spectralaln)
for units and supported intervals.

## Latest Verified Results (`results.json`, CPU 16, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.017` (max Alien `1.010`), exact 6-language checksum parity (`3085687085`, `3047602235`, `3798707777`, `1594436199`), `2.31x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **CIEDE2000 (500,000 pairs, `#1` overall):** Alien **137.90 ms** (**1.80x** vs C `248.74 ms`, **1.88x** Rust `259.89 ms`, **2.63x** Node `362.27 ms`, **3.81x** Go `525.89 ms`, **20.02x** Python/NumPy `2,760.85 ms`).
- **CAM16-UCS round-trip (200,000 colors, `#1` overall):** Alien **40.74 ms** (**2.31x** vs Rust `94.08 ms`, **2.33x** C `95.01 ms`, **3.14x** Node `128.09 ms`, **4.64x** Go `189.02 ms`, **24.24x** Python/NumPy `987.36 ms`).
- **Planckian CCT & Duv (50,000 chromaticities, `#1` overall):** Alien **67.55 ms** (**2.94x** vs Rust `198.85 ms`, **2.97x** C `200.85 ms`, **6.34x** Go `428.45 ms`, **6.52x** Node `440.77 ms`, **97.65x** Python/NumPy `6,596.60 ms`).
