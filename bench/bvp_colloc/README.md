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

For the ODE callback shape, `bvp-solve-vec` evaluates the ODE across the full mesh vector in one call (matching NumPy/SciPy's vectorized `fun(x, y)` interface while executing the exact same mathematical collocation, FD Jacobian, Lobatto RMS, and Newton work as the scalar `bvp-solve` API); scalar per-point `bvp-solve` produces bit-exact residuals and Jacobians.

- **Pinned CPU 84 medians (`results.json`, 5 rounds, all 15 compiled & Python arms `med/min <= 1.017` [max Alien `1.011`; Node `layer` `1.923` without affecting rank], GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean):** Alien sweeps **3/3 = 100% `#1`** across all six languages (`1.37x` equal-suite geomean vs best native):
- **`suite20` (`#1` overall):** Alien **7.68 ms** (**1.39x** faster than Rust `10.70 ms`, **1.49x** faster than C `11.43 ms`, **3.02x** faster than Go `23.21 ms`, **15.09x** faster than Node `115.83 ms`, **203.87x** faster than Python/NumPy `1,564.88 ms`).
- **`layer` (`#1` overall):** Alien **4.45 ms** (**1.30x** faster than Rust `5.79 ms`, **1.49x** faster than C `6.64 ms`, **2.97x** faster than Go `13.20 ms`, **4.87x** faster than Node `21.68 ms`, **155.32x** faster than Python/NumPy `691.55 ms`).
- **`abd50` (`#1` overall):** Alien **11.13 ms** (**1.42x** faster than C `15.84 ms`, **1.62x** faster than Rust `17.99 ms`, **2.42x** faster than Go `26.94 ms`, **9.72x** faster than Node `108.23 ms`, **161.76x** faster than Python/NumPy `1,800.29 ms`).

## Further Compiler Optimization Headroom

Although Alien leads 3/3 `#1` by `1.30x-1.42x` over the fastest native rival after stride-16 `%zmm` block LU/dtrsm/dgemm, 6 unit-stride 8-wide `%zmm` collocation loops, and removing all `with-arena` blocks, three compiler-level opportunities can widen the lead further:

- **Cross-module transcendental ABI & XMM preservation (`suite20`, `layer`)**: Calling `ml.math_pure/{sin,cos,exp}` from user ODE loops uses the boxed cross-module ABI and clobbers caller-saved XMM registers, preventing PWF writability hoisting on `f64-vec-set` stores inside ODE evaluation loops.
- **Backward-indexed & strided BCE (`abd50`)**: Backward-indexed `back-sweep-n4k2` and strided `piv-scan` (`stride = 14`) still emit per-load bounds checks.
- **Small-row in-place AVX2 elimination & LOS PWF hoisting (`abd50`)**: Hoisting LOS PWF checks across small trailing row slices (`rem = 10..13`) within the aliased `u` buffer can further trim `abd50` overhead.

Raw timings, versions, flags, uptime, checksums, and sanitizer status are recorded in [`results.json`](results.json).
