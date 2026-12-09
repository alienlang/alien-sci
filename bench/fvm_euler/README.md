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
