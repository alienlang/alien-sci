# Aerodynamics comparison

The [experimental package catalog](../../lib/exp/README.md#expaero_panel-expaero_vlm-and-expaero_gas) describes the solver APIs. Timings and raw samples live in [`results.json`](results.json).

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
