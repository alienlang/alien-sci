# Electromagnetic and Acoustic Wave FDTD Benchmark

Run from the repository root with `build/` in `PATH`:

```sh
PATH="$PWD/build:$PATH" ./bench/em_fdtd/run.aln
```

The runner builds all six independent implementations, verifies the C reference under ASan, UBSan, and LSan, checks exact quantized field checksums across every arm, and records five interleaved rounds in [`results.json`](results.json). Override compilers, runtimes, affinities, and repeat count with `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_PYTHON_BIN`, `ALIEN_NODE_BIN`, `ALIEN_FDTD_CPU_1`, `ALIEN_FDTD_CPU_8`, `ALIEN_FDTD_ROUNDS`, and `ALIEN_FDTD_OUT`. The pure Alien solver modules themselves have zero external dependencies.

- **`maxwell2d`:**
  - **Grid and steps:** 256 x 256, 300 steps
  - **Physics and numerical method:** 2D TMz staggered Yee grid, dielectric slab (`eps_r = 2.25` for `x >= 148`), 12-cell Roden-Gedney CPML on all 4 sides, soft Ricker point source
- **`maxwell3d`:**
  - **Grid and steps:** 48 x 48 x 48, 100 steps
  - **Physics and numerical method:** Full 3D 6-component vector Maxwell Yee grid, dielectric block (`eps_r = 2.25`), PEC boundaries, soft `Ez` Ricker point source
- **`acoustic2d`:**
  - **Grid and steps:** 256 x 256, 300 steps
  - **Physics and numerical method:** 2D staggered velocity-stress acoustic FDTD, heterogeneous impedance interface (`c = 1.5, rho = 2.0` for `x >= 148`), 12-cell Roden-Gedney CPML on all 4 sides, soft Ricker pressure source

## Recorded Medians (ms, 7 rotated rounds on CPU 158 / 8 distinct cores, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Clean, 3/3 `#1`)

All 21 arms have `med/min <= 1.114` (max 1c Alien `1.028`):

- **`maxwell2d` (`#1` overall):**
  - **Alien 1c:** **24.88** (**1.22x** Rust, **1.29x** C)
  - **C:** 31.99
  - **Rust:** 30.32
  - **Go:** 69.81
  - **Node:** 181.30
  - **NumPy:** 232.88
  - **Alien 8c:** 30.36
  - **Quantized checksums:** `35397:-15343:8211`
- **`maxwell3d` (`#1` overall):**
  - **Alien 1c:** **29.78** (**1.22x** Rust, **1.39x** C)
  - **C:** 41.43
  - **Rust:** 36.21
  - **Go:** 77.06
  - **Node:** 164.69
  - **NumPy:** 251.87
  - **Alien 8c:** 73.03
  - **Quantized checksums:** `23545:12021:6131`
- **`acoustic2d` (`#1` overall):**
  - **Alien 1c:** **30.56** (**1.19x** Rust, **1.28x** C)
  - **C:** 39.07
  - **Rust:** 36.37
  - **Go:** 70.12
  - **Node:** 172.79
  - **NumPy:** 253.86
  - **Alien 8c:** **20.85**
  - **Quantized checksums:** `115236:9536:87027`

## Methodology

All six implementations execute the same operator-split staggered Yee / Virieux leapfrog updates, Roden-Gedney CPML grading (`m = 3`, `kappa_max = 1.5`, `sigma_max = 3.2 * kappa_max * c_ref / d`, `alpha_max = 0.04 * c_ref / d`), and contiguous binary64 arrays. C builds with `-O3 -march=native -ffp-contract=fast`, Rust builds with `-C opt-level=3 -C target-cpu=native`, Go builds with `GOAMD64=v3`, Node warms V8 TurboFan once before timing, and NumPy uses contiguous 2D/3D slice views pinned to single-threaded BLAS/OpenMP. Each arm warms once and times full grid setup plus all steps, excluding checksum reduction. The `Alien 8c` arm uses bit-exact temporal-halo `pmap-vec` row-strip / z-slab parallelism.

For every sample, the runner verifies `round(1e7 * rms):round(1e7 * weighted_mean):round(1e4 * sum_sq)` against the sanitized C reference (`ASan+UBSan+LSan clean`). The pure test suite (`./tests/run_pkg_test.aln fdtd`) independently verifies raw IEEE-754 SHA-256 parity across `-O1`, `-O2`, `-O2 --gc-size 65536`, AArch64 `-O2`, and 1-core vs 8-core CPU affinities.
