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
Duv. See the [library catalog](../../lib/exp/README.md#expcolor_cie-color_ciealn-expcolor_cam16-color_cam16aln-and-expcolor_spectral-color_spectralaln)
for units and supported intervals.
