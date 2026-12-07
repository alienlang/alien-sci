# Nonlinear programming (SQP and interior point) benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/nlp_opt/run.aln --out-json bench/nlp_opt/results.json
```

Choose a quiet allowed logical CPU with `ALIEN_BENCH_CPU`. By default the runner does three timed rounds, rotating the arm order each round (`ALIEN_BENCH_ROUNDS` overrides the count). It records uptime before and after, and reports the median in-process time of the whole repetition loop. Timing excludes build, process startup, problem construction, checksum computation, and four untimed Node warmup passes. Set `ALIEN_PYTHON_BIN` to Python 3.9+ with NumPy and `ALIEN_NODE_BIN` to Node when the default interpreters are wrappers. `ALIEN_CC` defaults to Clang; `ALIEN_SANITIZER_CC` and `ALIEN_GCC` can locate a C compiler with ASan, UBSan, and LSan runtimes. Toolchain versions are recorded in `results.json`, with any build suffix after `+` removed. The script fails closed on a missing arm, a checksum mismatch, a non-repeatable iteration count, or a sanitizer diagnostic.

| Workload | Problems and repetitions |
|---|---|
| `hs` | HS71, HS06, HS07, HS14, HS21, HS35, HS41, HS51 and HS63, each solved by SQP and by the interior-point method, 200 times |
| `ctrl` | 32-variable minimum-energy control, both methods, 10 times |
| `pack` | 24-variable packing of 12 unit-diameter circles, both methods, 10 times |

- **Hock-Schittkowski suite**: standard formulations and starting points with exact first derivatives.
- **Control**: states `x1..x16` and controls `u0..u15` with `x0 = 0`, step `h = 0.25` and Euler dynamics `x(k+1) = x(k) + h (u(k) - sin x(k))` as 16 equalities, plus the terminal equality `x16 = 2`. It minimizes `h * sum u(k)^2` subject to `-2 <= u(k) <= 2`; the optimum `f = 5.43691298` has one control at its upper bound.
- **Packing**: minimizes `sum (x_i^2 + 2 y_i^2)` over 12 centres subject to the 66 pairwise constraints `|c_i - c_j|^2 >= 1` in the box `[-10, 10]^24`. The anisotropic weight removes the rotational symmetry, so the local optimum (`f = 27.6666667`) is isolated. The start is a jittered three-by-four grid; both methods reach the same optimum.

Every arm runs the same algorithms with the same constants: the Goldfarb-Idnani dual active-set QP with an l1-elastic fallback, Powell-damped BFGS, the l1 merit line search with second-order correction, and an IPOPT-style barrier method with an equilibrated Bunch-Kaufman `LDL^T`, inertia correction, filter line search and feasibility restoration. The interior-point Hessian is a symmetrized forward difference of the Lagrangian gradient in every arm. Both methods use tolerance `1e-8` and a 300-iteration budget. The C, Rust, Go and JavaScript kernels are generated into a temporary directory from the typed numerical code in [`baseline.py`](baseline.py) by [`emit_port.py`](emit_port.py), not wrappers around one compiled engine. The Python arm runs that same scalar code over NumPy arrays (element-by-element access, no vectorized NumPy or SciPy operations), so it measures interpreted execution of the matched algorithm rather than NumPy kernels; the Alien arm calls the [library](../../lib/exp/nlp_sqp.aln) implementations, which also validate problems, callbacks and results inside the timed loop.

C uses `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`. Every arm runs pinned to the same single logical CPU. The fingerprint is FNV-1a over the final `x` and `f` of every solve, each rounded to a signed `1e-6` absolute unit and encoded as a 32-bit little-endian word. The runner verifies that all six fingerprints match and that each arm's total iteration count repeats across rounds. Counts can differ slightly between arms: C and Go contract `a*b+c` into fused multiply-adds, and the finite-difference Hessian magnifies those last-bit differences. An untimed C run with all three sanitizers must match the same fingerprint. Raw timings, iteration counts, fingerprints and sanitizer status are in [`results.json`](results.json).

Median results of the recorded three-round run (milliseconds for the whole repetition loop; see [`results.json`](results.json) for samples, versions and uptime):

- **`hs`**: Alien 173.14, C 40.10, Rust 71.40, Go 74.23, Node 573.50, Python/NumPy 7,720.07.
- **`ctrl`**: Alien 157.10, C 123.56, Rust 89.29, Go 126.11, Node 289.36, Python/NumPy 35,196.59.
- **`pack`**: Alien 123.26, C 67.24, Rust 59.60, Go 86.63, Node 176.07, Python/NumPy 24,327.38.

Alien is 1.4x to 3.3x faster than Node and 45x to 224x faster than the scalar Python arm. It trails C by 1.3x (`ctrl`) to 4.3x (`hs`), and Rust and Go by 1.2x to 2.4x; the host was under a load average of about 50 during this run. The problems have at most 90 QP variables, and profiling spreads the remaining cost over vector allocation, copying and call overhead in the functional QP and KKT kernels rather than one hotspot. Since the adversarial-review fixes, the exported helpers revalidate their inputs on every call, which adds about 4% user-space instructions to `hs` (thousands of tiny solves) and nothing measurable to `ctrl` or `pack`.
