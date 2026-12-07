# Electromagnetic and Acoustic Wave FDTD Benchmark

Run from the repository root with `build/` in `PATH`:

```sh
PATH="$PWD/build:$PATH" ./bench/em_fdtd/run.aln
```

The runner builds all six independent implementations, verifies the C reference under ASan, UBSan, and LSan, checks exact quantized field checksums across every arm, and records five interleaved rounds in [`results.json`](results.json). Override compilers, runtimes, affinities, and repeat count with `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_PYTHON_BIN`, `ALIEN_NODE_BIN`, `ALIEN_FDTD_CPU_1`, `ALIEN_FDTD_CPU_8`, `ALIEN_FDTD_ROUNDS`, and `ALIEN_FDTD_OUT`. The pure Alien solver modules themselves have zero external dependencies.

| Workload | Grid and steps | Physics and numerical method |
|---|---|---|
| `maxwell2d` | 256 x 256, 300 steps | 2D TMz staggered Yee grid, dielectric slab (`eps_r = 2.25` for `x >= 148`), 12-cell Roden-Gedney CPML on all 4 sides, soft Ricker point source |
| `maxwell3d` | 48 x 48 x 48, 100 steps | Full 3D 6-component vector Maxwell Yee grid, dielectric block (`eps_r = 2.25`), PEC boundaries, soft `Ez` Ricker point source |
| `acoustic2d` | 256 x 256, 300 steps | 2D staggered velocity-stress acoustic FDTD, heterogeneous impedance interface (`c = 1.5, rho = 2.0` for `x >= 148`), 12-cell Roden-Gedney CPML on all 4 sides, soft Ricker pressure source |

## Recorded Medians (ms, 5 rotated rounds; 1-core baselines vs 1-core & 8-core `pmap-vec` Alien)

| Workload | Alien 1c | C | Rust | Go | Node | NumPy | Alien 8c | Quantized checksums |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| `maxwell2d` | 82.29 | 28.30 | 26.20 | 67.51 | 143.38 | 189.22 | 29.96 | `35397:-15343:8211` |
| `maxwell3d` | 63.81 | 26.39 | 26.71 | 74.16 | 135.97 | 200.25 | 43.75 | `23545:12021:6131` |
| `acoustic2d` | 94.34 | 34.02 | 33.36 | 68.07 | 128.66 | 207.85 | 35.63 | `115236:9536:87027` |

## Methodology

All six implementations execute the same operator-split staggered Yee / Virieux leapfrog updates, Roden-Gedney CPML grading (`m = 3`, `kappa_max = 1.5`, `sigma_max = 3.2 * kappa_max * c_ref / d`, `alpha_max = 0.04 * c_ref / d`), and contiguous binary64 arrays. C builds with `-O3 -march=native -ffp-contract=fast`, Rust builds with `-C opt-level=3 -C target-cpu=native`, Go builds with `GOAMD64=v3`, Node warms V8 TurboFan once before timing, and NumPy uses contiguous 2D/3D slice views pinned to single-threaded BLAS/OpenMP. Each arm warms once and times full grid setup plus all steps, excluding checksum reduction. The `Alien 8c` arm uses bit-exact temporal-halo `pmap-vec` row-strip / z-slab parallelism.

For every sample, the runner verifies `round(1e7 * rms):round(1e7 * weighted_mean):round(1e4 * sum_sq)` against the sanitized C reference (`ASan+UBSan+LSan clean`). The pure test suite (`./tests/run_exp_pkg_test.aln fdtd`) independently verifies raw IEEE-754 SHA-256 parity across `-O1`, `-O2`, `-O2 --gc-size 65536`, AArch64 `-O2`, and 1-core vs 8-core CPU affinities.
