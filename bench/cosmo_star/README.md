# Cosmology and stellar benchmarks

Run `./bench/cosmo_star/run.aln` from the repository root after building the Alien compiler and tools. The harness requires GCC, Clang with ASan/UBSan/LSan, Rust, Go, direct Node, Python with NumPy, `taskset`, `timeout`, and `uptime`. Set `ALIEN_COSMO_CPU` to an idle logical CPU. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` select executables. `ALIEN_COSMO_ROUNDS` defaults to five. `ALIEN_COSMO_OUT` overrides the output path.

All arms take the same deterministic inputs, use binary64, and run the same numerical methods. The Python arm batches independent Voigt recurrences with NumPy and uses scalar Python for the adaptive integrators.

- **Catalog:** 25,000 redshifts through one open CPL dark energy model. Eight-point composite Gauss-Legendre integrates comoving distance and lookback time together; pairs of half-panels control subdivision. The digest includes distance modulus, lookback, all four distances, and full-sky volume.
- **Stars:** 200 central pressures with `K=1`, `gamma=2`, and `G=c=1`. Step-doubled RK4 advances the same Tooper equations in the radial and inverse surface charts; the digest includes radius, mass, compactness, and dimensionless surface coordinates.
- **Spectrum:** 100,000 damping/offset pairs exercise the 48-coefficient Weideman rational core and a 12-term inverse-square wing recurrence, with offsets through 999 and damping through 96.

Each digest folds every output lane in order: multiply by the workload's documented output scale, add `0.25`, truncate, XOR into a 32-bit accumulator, and multiply by the FNV prime modulo `2^32`. Catalog scales are `1e3` for distances, `1e6` for distance modulus and time, and `1e-5` for volume. Stellar outputs use `1e6`; spectral outputs use `1e7`. No Node `BigInt` is needed. Digests must match the separately instrumented Clang C11 binary, not just another timing arm.

C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. Node warms each kernel with 600 calls and each workload with three complete passes. All measured arms are pinned to the same logical CPU. The timings include input generation and checksumming, but exclude compilation, startup, warmup, and output formatting. The harness rotates arm order and writes [all timings, checksums, tool versions, and uptime](results.json) only when every sample and sanitizer run passes.
