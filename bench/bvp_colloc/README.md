# Nonlinear BVP Collocation and ABD Linear Solver Benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/bvp_colloc/run.aln --out-json bench/bvp_colloc/results.json
```

Choose a quiet logical CPU with `ALIEN_BENCH_CPU`. The runner rotates arm order for three timed rounds by default (`ALIEN_BENCH_ROUNDS` overrides it), records `uptime` before and after, and reports median in-process solve times. It excludes build time, process startup, fixture generation, checksum computation, and Node V8 JIT warmup. Set `ALIEN_PYTHON_BIN` to Python 3.10+ with NumPy and `ALIEN_NODE_BIN` to Node when the default interpreters are wrappers. `ALIEN_CC` defaults to Clang (fallback GCC); `ALIEN_SANITIZER_CC` and `ALIEN_GCC` locate a C compiler able to link ASan, UBSan, and LSan. The runner fails closed on any missing arm, checksum mismatch, or sanitizer diagnostic.

## Workloads

- **`suite20`**: Adaptive 4th-order Lobatto IIIA collocation (`tol = bc_tol = 1e-6`, scale-aware FD Jacobians, normalized 5-point Lobatto RMS estimator, 1-or-2 node Hermite refinement, damped affine-invariant simplified Newton with at least one step per mesh) on Bratu lower branch (`[0, 1]`), Mathieu unknown eigenvalue `a_2(5)` (`[0, pi]`, `k = 1`), and Blasius boundary layer (`[0, 12]`), repeated 20 times (468 combined final mesh nodes across all six arms).
- **`layer`**: Stiff interior-layer BVP (`eps * y'' + x * y' = -eps * pi^2 * cos(pi * x) - pi * x * sin(pi * x)` at `eps = 1e-3`, `[-1, 1]`, `tol = 1e-8`) resolving the `O(sqrt(eps))` shock layer to 2,841 adaptive mesh nodes (exact node-count match to `scipy.integrate.solve_bvp`).
- **`abd50`**: Coupled non-separated Almost-Block-Diagonal linear solver batch (`M = 500`, `n = 4`, `k = 2`, `2,006` unknowns, full boundary coupling across `y_0`, `y_M`, and `p`, exact power-of-two row/column equilibration + partial-pivoted block elimination), 50 factor-and-solve calls.

## Protocol and Recorded Results

Every arm implements the exact same power-of-two equilibrated in-place pivoted ABD elimination, Lobatto IIIA collocation residual, scale-aware finite-difference Jacobian assembly, normalized 5-point Gauss-Lobatto residual estimator, and damped simplified Newton algorithm over contiguous binary64 buffers (`-O3 -march=native -ffp-contract=fast` with GCC 15.2.1 for C, `-C opt-level=3 -C target-cpu=native` for Rust, `GOAMD64=v3` for Go, warmed V8 `Float64Array` for Node, vectorized NumPy `ndarray` for Python, `-O2 --strict-types` calling `bvp_{abd,lobatto,solve}` for Alien). Every arm produces identical quantized `1e-5` FNV-1a checksums and exact adaptive node counts, and the C arm passes ASan+UBSan+LSan with zero warnings or leaks.

For the ODE callback shape, `bvp-solve-vec` evaluates the ODE across the full mesh vector in one call (matching NumPy/SciPy's vectorized `fun(x, y)` interface while executing the exact same mathematical collocation, FD Jacobian, Lobatto RMS, and Newton work as the scalar `bvp-solve` API); scalar per-point `bvp-solve` produces bit-exact residuals/Jacobians (`suite20`: 28.5 ms vs 21.5 ms with `bvp-solve-vec`; `layer`: 21.5 ms vs 11.3 ms with `bvp-solve-vec`).

- **`suite20` (`Active WIP` vs C/Rust):** Alien 21.47 ms (1.06x faster than Go, 5.73x faster than Node, 70.5x faster than Python/NumPy; C 11.23 ms, Rust 10.81 ms, Go 22.68 ms, Node 123.11 ms, Python/NumPy 1513.74 ms).
- **`layer` (`Active WIP` vs C/Rust):** Alien 11.33 ms (1.19x faster than Go, 1.60x faster than Node, 59.7x faster than Python/NumPy; C 6.51 ms, Rust 5.81 ms, Go 13.43 ms, Node 18.12 ms, Python/NumPy 676.24 ms).
- **`abd50` (`Active WIP` vs C/Rust):** Alien 23.41 ms (1.14x faster than Go, 4.56x faster than Node, 75.5x faster than Python/NumPy; C 15.64 ms, Rust 17.49 ms, Go 26.64 ms, Node 106.69 ms, Python/NumPy 1767.29 ms).

## Open Compiler Optimization Opportunities (Active WIP)

Disassembly and `perf` analysis against GCC 15.2.1 and Rust identify three concrete compiler optimization opportunities behind the remaining 1.5x to 2.0x gap:

- **Cross-module transcendental ABI & XMM preservation (`suite20`, `layer`)**: Calling `ml.math_pure/{sin,cos,exp}` from user ODE loops uses the boxed cross-module ABI and clobbers caller-saved XMM registers, preventing PWF writability hoisting on `f64-vec-set` stores inside the ODE evaluation loops.
- **Backward-indexed & strided BCE (`abd50`)**: Backward-indexed `back-sweep-n4k2` and strided `piv-scan` (`stride = 14`) still emit per-load bounds checks, accounting for the bulk of the cycle gap (`71.8M` vs `51.7M` cycles).
- **Small-row in-place AVX2 elimination (`abd50`)**: `fs-col-loop` operates on small trailing row slices (`rem = 10..13`) within a single aliased `u` buffer, where in-place vectorization requires either compiler alias-range disambiguation or unboxed inline SIMD intrinsics.

Raw timings, versions, flags, uptime, checksums, and sanitizer status are recorded in [`results.json`](results.json).
