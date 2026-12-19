# Cosmology and stellar benchmarks

Run `./bench/cosmo_star/run.aln` from the repository root after building the Alien compiler and tools. The harness requires GCC, Clang with ASan/UBSan/LSan, Rust, Go, direct Node, Python with NumPy, `taskset`, `timeout`, and `uptime`. Set `ALIEN_COSMO_CPU` to an idle logical CPU. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` select executables. `ALIEN_COSMO_ROUNDS` defaults to five. `ALIEN_COSMO_OUT` overrides the output path.

All arms take the same deterministic inputs, use binary64, and run the same numerical methods. The Python arm batches independent Voigt recurrences with NumPy and uses scalar Python for the adaptive integrators.

- **Catalog:** 25,000 redshifts through one open CPL dark energy model. Eight-point composite Gauss-Legendre integrates comoving distance and lookback time together; pairs of half-panels control subdivision. The digest includes distance modulus, lookback, all four distances, and full-sky volume.
- **Stars:** 200 central pressures with `K=1`, `gamma=2`, and `G=c=1`. Step-doubled RK4 advances the same Tooper equations in the radial and inverse surface charts; the digest includes radius, mass, compactness, and dimensionless surface coordinates.
- **Spectrum:** 100,000 damping/offset pairs exercise the 48-coefficient Weideman rational core and a 12-term inverse-square wing recurrence, with offsets through 999 and damping through 96.

Each digest folds every output lane in order: multiply by the workload's documented output scale, add `0.25`, truncate, XOR into a 32-bit accumulator, and multiply by the FNV prime modulo `2^32`. Catalog scales are `1e3` for distances, `1e6` for distance modulus and time, and `1e-5` for volume. Stellar outputs use `1e6`; spectral outputs use `1e7`. No Node `BigInt` is needed. Digests must match the separately instrumented Clang C11 binary, not just another timing arm.

C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. Node warms each kernel with 600 calls and each workload with three complete passes. All measured arms are pinned to the same logical CPU. The timings include input generation and checksumming, but exclude compilation, startup, warmup, and output formatting. The harness rotates arm order and writes [all timings, checksums, tool versions, and uptime](results.json) only when every sample and sanitizer run passes.

## Verified Results (`results.json`, CPU 158, 7 Rounds, 3/3 `#1`)

Pinned logical CPU `158`, 7 interleaved rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=fast`, Clang 21.1.0 C ASan+UBSan+LSan clean, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 (all 18 arms `med/min <= 1.047`, max Alien `1.006`):

- **`catalog` (`#1` overall):** Alien **`29.38 ms`** vs Rust `57.33 ms` (**1.95x**), C `67.02 ms` (**2.28x**), Node `90.73 ms` (**3.09x**), Go `157.90 ms` (**5.37x**), Python/NumPy `862.22 ms` (**29.3x**).
- **`stars` (`#1` overall):** Alien **`36.34 ms`** vs Rust `36.53 ms` (**1.01x**), C `42.67 ms` (**1.17x**), Node `89.61 ms` (**2.47x**), Go `114.58 ms` (**3.15x**), Python/NumPy `1,565.56 ms` (**43.1x**).
- **`spectrum` (`#1` overall):** Alien **`5.99 ms`** vs C `7.84 ms` (**1.31x**), Go `11.69 ms` (**1.95x**), Rust `12.33 ms` (**2.06x**), Node `12.57 ms` (**2.10x**), Python/NumPy `28.47 ms` (**4.75x**).
