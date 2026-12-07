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

Every arm implements the exact same power-of-two equilibrated in-place pivoted ABD elimination, Lobatto IIIA collocation residual, scale-aware finite-difference Jacobian assembly, normalized 5-point Gauss-Lobatto residual estimator, and damped simplified Newton algorithm over contiguous binary64 buffers (`-O3 -march=native -ffp-contract=fast` for C, `-C opt-level=3 -C target-cpu=native` for Rust, `GOAMD64=v3` for Go, warmed V8 `Float64Array` for Node, vectorized NumPy `ndarray` for Python, `-O2 --strict-types` calling `exp.bvp_{abd,lobatto,solve}` for Alien). Every arm produces identical quantized `1e-5` FNV-1a checksums and exact adaptive node counts, and the C arm passes ASan+UBSan+LSan with zero warnings or leaks.

- **`suite20`**: Alien 41.71 ms (2.57x faster than Node, 34.3x faster than Python/NumPy; C 17.78 ms, Rust 9.17 ms, Go 19.12 ms, Node 107.28 ms, Python/NumPy 1432.57 ms).
- **`layer`**: Alien 21.86 ms (29.0x faster than Python/NumPy; C 9.86 ms, Rust 4.94 ms, Go 10.97 ms, Node 20.25 ms, Python/NumPy 634.71 ms).
- **`abd50`**: Alien 65.48 ms (1.44x faster than Node, 25.9x faster than Python/NumPy; C 13.69 ms, Rust 13.93 ms, Go 22.80 ms, Node 94.03 ms, Python/NumPy 1692.86 ms).

Raw timings, versions, flags, uptime, checksums, and sanitizer status are recorded in [`results.json`](results.json).
