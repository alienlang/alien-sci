# Finite-volume Euler benchmark

Run from the repository root with `build/` in `PATH`:

```sh
PATH="$PWD/build:$PATH" ./bench/fvm_euler/run.aln
```

The runner builds the six independent implementations, first checks C under ASan/UBSan/LSan, and collects five interleaved rounds by default. Use `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_PYTHON_BIN` or `ALIEN_NODE_BIN` to select alternate runtimes, `ALIEN_FVM_CPU_1` and `ALIEN_FVM_CPU_8` to pin to physical cores, and `ALIEN_FVM_ROUNDS` to set the repeat count. `ALIEN_FVM_OUT` overrides the [JSON output](results.json). No external tools are needed to build or use the pure solver modules themselves.

- **`sod`:**
  - **Grid/corpus:** 2,048 cells, 300 steps
  - **Numerical method:** Conservative WENO5-JS, HLLC, SSP-RK3, outflow
- **`vortex`:**
  - **Grid/corpus:** 96 × 96 cells, 80 steps
  - **Numerical method:** Van Leer MUSCL in primitives, HLLC, SSP-RK2, periodic
- **`exact`:**
  - **Grid/corpus:** 40,000 Riemann problems
  - **Numerical method:** Analytic pressure seed, residual-selected bracket, safeguarded Newton/bisection

The PDE tasks use the same adaptive CFL of 0.45, packed binary64 cell-major fields, and positivity retry policy. The vortex 8c column changes only Alien row-strip parallelism. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, Go uses `GOAMD64=v3`, and Node warms in the same process before timing. NumPy vectorizes independent face evaluations and pressure solves; native arms use scalar stencils. In-process timing includes initialization and simulation, but excludes compilation, runtime startup, and checksumming. Allocation, compiler contraction, and vectorization strategies can differ among implementations.

For each field the runner compares `round(10^4 * sum(q[i] * (1 + (13*i) mod 97)) / n)` exactly in every sample, including the sanitized C samples. This is a quantized numerical cross-check, not a bitwise equivalence claim about six language runtimes. The pure Alien test suite separately checks raw IEEE-754 SHA-256 parity across optimization and heap settings, AArch64, and CPU counts.

## Latest Verified Results (`results.json`, CPU 50 / 8-Core `26,34,36,50,52,64,66,116`, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 19 arms `med/min <= 1.123` (max 1c Alien `1.010`), exact 6-language weighted field checksum parity (`275179:13226:672596`, `486779:486458:243069:1522196`, `3579105:51660`), `2.05x` equal-suite geomean vs best native (`3/3 #1` clean sweep on single core):

- **`sod` (`#1` overall):** Alien 1c **80.28 ms** (**2.93x** vs Rust `235.06 ms`, **4.25x** C `341.47 ms`, **6.57x** Go `527.14 ms`, **8.80x** Node `706.48 ms`, **26.74x** NumPy `2,146.99 ms`).
- **`vortex` (`#1` overall):** Alien 1c **199.23 ms** (**2.79x** vs Rust `556.53 ms`, **3.24x** C `646.39 ms`, **6.54x** Go `1,302.83 ms`, **7.37x** Node `1,469.05 ms`, **9.03x** NumPy `1,798.47 ms`); Alien 8c **77.37 ms** (**2.57x** scaling over 1c).
- **`exact` (`#1` overall):** Alien 1c **19.00 ms** (**1.05x** vs Rust `19.90 ms`, **1.06x** C `20.08 ms`, **1.66x** Node `31.60 ms`, **1.88x** Go `35.77 ms`, **7.19x** NumPy `136.54 ms`).
