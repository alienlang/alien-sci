# Aerodynamics comparison

The [library package catalog](../../lib/README.md#aero_panel-aero_vlm-and-aero_gas) describes the solver APIs. Timings and raw samples live in [`results.json`](results.json).

## Workloads

- `vlm`: Full 32 × 8 lattice of a swept, tapered, twisted wing with dihedral. Assemble the finite-bound and semi-infinite-leg Biot-Savart AIC, solve the load and incidence-derivative RHS together, integrate moments and Trefftz-plane induced drag.
- `panel`: NACA 2412 with 200 panels at 20 angles from −0.12 to 0.108 radians. Each angle builds and factors the linear-vortex system with the same Kutta constraint, then integrates surface pressure and circulation.
- `gas`: 50,000 attached oblique shocks (alternating weak and strong branches) and Prandtl-Meyer forward/inverse round trips. The shock uses bracketed shock-angle bisection, and PM uses safeguarded Newton steps within a factor-of-two Mach bracket.

The six arms use double precision, the same physical formulas and discretizations, and partial-pivot row elimination. NumPy broadcasts the assembly, elimination updates, and independent gas states. C may contract floating-point operations. Three independent weighted sums per workload are multiplied by 10⁷ and rounded to the nearest integer (ties away from zero); the runner verifies every sample against sanitized C before writing the scorecard. These are quantized workload checks, not bitwise equality across languages.

## Reproduce

From the repo root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_AERO_CPU=0 ./bench/aero_vlm/run.aln
```

The runner needs GCC, Clang with ASan/UBSan/LSan, rustc, Go, Node, Python with NumPy, and Linux `taskset`. Override compiler/interpreter paths with `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`. `ALIEN_AERO_CPU` chooses an allowed CPU; `ALIEN_AERO_ROUNDS` defaults to five. C is built with `-O3 -march=native -ffp-contract=fast`, Rust with `-C opt-level=3 -C target-cpu=native`, Go with `GOAMD64=v3`. The single-thread measurements exclude process startup, compilation, final checksum formatting, and Node's untimed warmup (500 VLM solves and 15 full calls for each longer workload). Elapsed times are per workload, not per panel or per gas state.

## Latest Verified Results (`results.json`, CPU 50, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.052` (max Alien `1.021`), exact 6-language quantized checksum parity (`10830171:4260249:76375987`, `201519983:-79074304:-12247423`, `4073677970:24517391661:8568110159`), `2.40x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`vlm` (`#1` overall):** Alien **1.509 ms** (**1.32x** vs Rust `1.997 ms`, **1.44x** C `2.172 ms`, **4.32x** Go `6.513 ms`, **7.17x** Node `10.81 ms`, **25.13x** NumPy `37.92 ms`).
- **`panel` (`#1` overall):** Alien **21.91 ms** (**2.42x** vs C `52.96 ms`, **2.52x** Rust `55.24 ms`, **4.64x** Go `101.78 ms`, **6.31x** Node `138.33 ms`, **9.89x** NumPy `216.63 ms`).
- **`gas` (`#1` overall):** Alien **25.32 ms** (**4.30x** vs C `108.74 ms`, **4.77x** Rust `120.67 ms`, **5.02x** Node `127.18 ms`, **5.63x** Go `142.64 ms`, **8.46x** NumPy `214.17 ms`).
