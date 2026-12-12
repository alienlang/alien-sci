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

## Latest Verified Results (CPU 32, C ASan+UBSan+LSan Clean)

- **Powder XRD synthesis (`w0`):** Alien **55.09 ms** (`#1` overall; 3.81x faster than Go `209.87 ms`, 4.60x faster than C `253.40 ms` and Rust `254.17 ms`).
- **Reciprocal basis + 27-cell minimum image (`w1`):** Alien **1.551 ms** (pure-XMM `adj-col` and `abs-le?` avoiding GPR-XMM `movq` stalls; within 1.025x of C `1.513 ms`, 1.57x faster than Go `2.440 ms`; vs Rust `1.005 ms`).
- **Tight-binding DOS + Debye heat capacity (`w2`):** Alien **8.447 ms** (nested `(k, j)` DOS loop matching C/Rust; 1.09x faster than Go `9.178 ms`; vs Rust `7.515 ms`, C `7.674 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Per-call `Result` / `f64-vec` allocation on scalar public APIs (`w1`, `w2`):** `cryst-reciprocal` allocates a fresh 9-lane `f64-vec` and `Result` wrapper per call, and `cryst-min-image` / `cryst-cubic-band` return boxed `Result` values across 25,000-40,000 scalar calls. Escape-analyzed `Result` unboxing and scalar-replacement across module boundaries are Active WIP.
