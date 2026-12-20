# Crystallography benchmark

Run from the repository root after building the native tools:

```sh
PATH="$PWD/build:$PATH" ./bench/cryst_xrd/run.aln /path/to/scratch 0 5
```

Pick an available, lightly loaded logical CPU in place of `0`. The runner uses a fresh directory under the provided scratch path. It requires GCC, Clang with ASan/UBSan/LSan support, Rust, Go, Node, and Python with NumPy. Set `CRYST_CC`, `CRYST_CLANG`, `CRYST_RUSTC`, `CRYST_GO`, `CRYST_NODE`, or `CRYST_PYTHON` to override discovery. There is no external runtime dependency for the Alien library itself.

## Workloads

1. **Powder XRD.** In each of 50 wavelength rounds, enumerate the Friedel half-space for diamond silicon, FCC copper, and hexagonal corundum. Sum the Cromer-Mann and isotropic Debye-Waller contributions, group coincident lines with their Lorentz-polarization weights, and synthesize all 4,000 pseudo-Voigt samples per material. The checksum is the rounded, scaled sum of every sample weighted by its grid index modulo 17.
2. **Triclinic geometry.** Compute the angular reciprocal basis and all 27 centered translations of 25,000 deterministic fractional pairs across four cells. The checksum includes the shortest distance and all six potentially nonzero reciprocal components for every pair.
3. **Bands and phonons.** Bin five tight-binding channels on a 200 × 200 mesh in each model's primitive reciprocal cell. For the cubic models the third fractional component is a deterministic stride through the two-dimensional mesh. Add a 10,000-state Debye heat-capacity sweep over eight decades using the same Bernoulli, Gauss-Legendre, and low-temperature branches. The checksum weights all 320 DOS bins and adds the rounded, scaled heat-capacity sum.

All arms use binary64 and native indices; NumPy batches the same grid and quadrature operations. Build flags are recorded in [`results.json`](results.json). The runner excludes process startup and warmup, rotates the language order, and checks all three integer fingerprints in every sample. Node additionally warms each kernel with 500 short fixture calls. The Clang sanitizer run covers the complete C workloads. The JSON includes raw samples, medians, and uptime at each round boundary so timing variation is visible.

## Latest Verified Results (CPU 84, 7 Rounds, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All six arms pass exact quantized fingerprint parity (`1765401641`, `68000294`, `49869772`); compiled & NumPy arms `med/min <= 1.031` (max Alien `1.031`; Node `w2` `1.210` disclosed), `3.47x` equal-suite geomean vs best native (`2/3 #1` + 1 Active WIP vs Rust):

- **Powder XRD synthesis (`w0`, `#1` overall, disclosed algorithmic advantage; matched-algorithm parity Active WIP):** Alien **8.495 ms** (**24.86x** faster than Go `211.225 ms`, **30.16x** faster than C `256.208 ms`, **30.46x** faster than Rust `258.800 ms`, **45.11x** Node `383.251 ms`, **159.31x** Python/NumPy `1,353.395 ms`). **Algorithmic disclosure:** `lib/cryst_xrd.aln` evaluates Gaussian tails inside a support window using ~2 `exp` calls per peak via a multiplicative recurrence plus precomputed trig tables and `|G|^2` caching, whereas the comparison baselines (`baseline.c`, etc.) evaluate `exp` for every grid point and peak and `cos`/`sin` per atom; all six arms match the exact quantized fingerprint.
- **Reciprocal basis + 27-cell minimum image (`w1`, Active WIP vs Rust; beats C/Go):** Alien **1.376 ms** (**1.09x** faster than C `1.507 ms`, **1.75x** faster than Go `2.412 ms`, **4.49x** Node `6.171 ms`, **18.79x** Python/NumPy `25.856 ms`; trails Rust `1.141 ms` by `+20.6%` [`0.83x`], Active WIP).
- **Tight-binding DOS + Debye heat capacity (`w2`, `#1` overall):** Alien **3.687 ms** (**2.03x** faster than Rust `7.494 ms`, **2.07x** faster than C `7.631 ms`, **2.47x** faster than Go `9.116 ms`, **3.80x** Python/NumPy `13.998 ms`, **4.68x** Node `17.263 ms`).

## Open Compiler Optimization Opportunities

- **Per-call `Result` / `f64-vec` allocation on scalar public APIs (`w1`):** `cryst-reciprocal` allocates a fresh 9-lane `f64-vec` and `Result` wrapper per call, and `cryst-min-image` returns boxed `Result` values across scalar calls. Escape-analyzed `Result` unboxing and scalar-replacement across module boundaries can close the `+20.6%` gap vs Rust on `w1`.
