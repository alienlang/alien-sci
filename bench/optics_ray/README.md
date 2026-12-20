# Centered optics benchmark

This benchmark compares the production Alien optics API with C, Rust, Go,
warmed Node, and NumPy. [Raw samples and tool versions](results.json) include
per-workload medians, the checksum for each output, and host load averages.

From the repository root, with the native tools on `PATH`:

```sh
scratch=$(mktemp -d)
./bench/optics_ray/run.aln "$scratch" 0 3
```

Choose a logical CPU allowed by your affinity mask. Use `OPTICS_CC`,
`OPTICS_CLANG`, `OPTICS_RUSTC`, `OPTICS_GO`, `OPTICS_NODE`, or `OPTICS_PYTHON`
to override tool discovery. Python needs NumPy for the comparison, not for the
Alien library. Clang needs its address, UB, and leak sanitizer runtimes. The
harness requires successful sanitizer and numerical checks before writing JSON.

- **Ray bundle:** Trace 50,000 input rays through six centered surfaces in a
  synthetic Cooke-form triplet and one flat detector. All arms use the same
  even-asphere sag and derivative, nearest-forward conic seed, scale-aware Newton
  convergence, vector Snell law, and path accumulation.
  Hash detector x/y and OPL in ray order. Every fixture ray traverses all seven
  surfaces; the production API also checks inputs and handles nonconvergence,
  backtracking, TIR, and apertures outside this fixture.
- **Wavefront:** Synthesize 36 normalized Noll modes on a 128 × 128 pupil via
  the Jacobi radial recurrence. Hash every sample, including the zero samples
  outside the disk.
- **Diffraction:** Ten phase screens on a 128 × 128 circular pupil, zero-padded
  to 256 × 256. Apply two separable complex radix-4 Stockham FFTs, one for the
  unit-energy PSF and one for the DC-normalized complex OTF. Hash the entire
  PSF and all real OTF, imaginary OTF, and MTF lanes. Alien uses split buffers
  and tiled passes; native scalar arms use interleaved buffers; NumPy batches
  butterflies over arrays. NumPy does not substitute a different FFT library.

Measurements include fixture construction, outputs and the common checksum.
Each arm makes 520 small warmup calls per workload before the timed samples.
Inputs use native binary64 and fixed-width index arithmetic, with JS `Number`
and `Math.imul` rather than `BigInt`. Quantization is
`floor(value * 100000 + 0.5)`, folded in order into a 32-bit checksum. This is a
reproducibility check for the fixtures, not evidence of bitwise cross-language
floating-point equality. See the [optics API and oracle guide](../../lib/README.md#optics_ray-optics_gauss-and-optics_zernike)
for physical tolerances and sign conventions.

## Latest Verified Results (`results.json`, CPU 60, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.050` (max Alien `1.050`), exact 6-language quantized checksum parity (`3860653390`, `782232013`, `2256939660`), `3.91x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **Ray bundle (`rays`, `#1` overall):** Alien **18.95 ms** (**1.68x** vs C `31.75 ms`, **1.68x** Rust `31.92 ms`, **1.84x** Go `34.90 ms`, **1.84x** Node `34.96 ms`, **3.14x** Python/NumPy `59.58 ms`).
- **Wavefront (`synth`, `#1` overall):** Alien **0.381 ms** (**19.00x** vs C `7.245 ms`, **20.59x** Rust `7.852 ms`, **24.03x** Go `9.161 ms`, **29.67x** Python/NumPy `11.314 ms`, **31.88x** Node `12.155 ms`).
- **Diffraction (`diffract`, `#1` overall):** Alien **23.85 ms** (**1.88x** vs C `44.81 ms`, **2.06x** Go `49.06 ms`, **2.27x** Rust `54.11 ms`, **4.89x** Node `116.59 ms`, **17.31x** Python/NumPy `412.86 ms`).
