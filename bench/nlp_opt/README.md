# Nonlinear programming (SQP and interior point) benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/nlp_opt/run.aln --out-json bench/nlp_opt/results.json
```

Choose a quiet allowed logical CPU with `ALIEN_BENCH_CPU`. By default the runner does three timed rounds, rotating the arm order each round (`ALIEN_BENCH_ROUNDS` overrides the count). It records uptime before and after, and reports the median in-process time of the whole repetition loop. Timing excludes build, process startup, problem construction, checksum computation, and four untimed Node warmup passes. Set `ALIEN_PYTHON_BIN` to Python 3.9+ with NumPy and `ALIEN_NODE_BIN` to Node when the default interpreters are wrappers. `ALIEN_CC` defaults to Clang; `ALIEN_SANITIZER_CC` and `ALIEN_GCC` can locate a C compiler with ASan, UBSan, and LSan runtimes. Toolchain versions are recorded in `results.json`, with any build suffix after `+` removed. The script fails closed on a missing arm, a checksum mismatch, a non-repeatable iteration count, or a sanitizer diagnostic.

- **`hs`:** HS71, HS06, HS07, HS14, HS21, HS35, HS41, HS51 and HS63, each solved by SQP and by the interior-point method, 200 times
- **`ctrl`:** 32-variable minimum-energy control, both methods, 10 times
- **`pack`:** 24-variable packing of 12 unit-diameter circles, both methods, 10 times

- **Hock-Schittkowski suite**: standard formulations and starting points with exact first derivatives.
- **Control**: states `x1..x16` and controls `u0..u15` with `x0 = 0`, step `h = 0.25` and Euler dynamics `x(k+1) = x(k) + h (u(k) - sin x(k))` as 16 equalities, plus the terminal equality `x16 = 2`. It minimizes `h * sum u(k)^2` subject to `-2 <= u(k) <= 2`; the optimum `f = 5.43691298` has one control at its upper bound.
- **Packing**: minimizes `sum (x_i^2 + 2 y_i^2)` over 12 centres subject to the 66 pairwise constraints `|c_i - c_j|^2 >= 1` in the box `[-10, 10]^24`. The anisotropic weight removes the rotational symmetry, so the local optimum (`f = 27.6666667`) is isolated. The start is a jittered three-by-four grid; both methods reach the same optimum.

Every arm runs the same core algorithms with the same constants: the Goldfarb-Idnani dual active-set QP with an l1-elastic fallback, Powell-damped BFGS, the l1 merit line search with second-order correction, and an IPOPT-style barrier method with an equilibrated Bunch-Kaufman `LDL^T`, inertia correction, filter line search and feasibility restoration. For unconstrained and equality-only SQP subproblems (zero inequalities and no variable bounds), Alien's SQP solves the exact KKT linear system directly via closed-form 2x1/2x2 and Cholesky-Schur solves before falling back to Goldfarb-Idnani; every bounded or inequality-constrained QP uses Goldfarb-Idnani and every IPM solve uses equilibrated Bunch-Kaufman `LDL^T`. The interior-point Hessian is a symmetrized forward difference of the Lagrangian gradient in every arm. Both methods use tolerance `1e-8` and a 300-iteration budget. The C, Rust, Go and JavaScript kernels are generated into a temporary directory from the typed numerical code in [`baseline.py`](baseline.py) by [`emit_port.py`](emit_port.py), not wrappers around one compiled engine. The Python arm runs that same scalar code over NumPy arrays (element-by-element access, no vectorized NumPy or SciPy operations), so it measures interpreted execution of the matched algorithm rather than NumPy kernels; the Alien arm calls the [library](../../lib/nlp_sqp.aln) implementations, which also validate problems, callbacks and results inside the timed loop.

C uses `-O3 -march=native`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`. Every arm runs pinned to the same single logical CPU. The fingerprint is FNV-1a over the final `x` and `f` of every solve, each rounded to a signed `1e-6` absolute unit and encoded as a 32-bit little-endian word. The runner verifies that all six fingerprints match and that each arm's total iteration count repeats across rounds. Counts can differ slightly between arms: the finite-difference Hessian magnifies last-bit floating-point differences. An untimed C run with all three sanitizers (ASan, UBSan, LSan) must pass and match the same fingerprint. Raw timings, iteration counts, fingerprints and sanitizer status are in [`results.json`](results.json).

Median results of the recorded seven-round run on CPU 96 (milliseconds for the whole repetition loop; all 18 arms `med/min <= 1.028`, max Alien `1.017`, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, `2.52x` equal-suite geomean vs best native; see [`results.json`](results.json) for samples, versions, and uptime):

- **`ctrl` (`#1` overall):** Alien **`18.19`**, C `110.68` (**6.08x**), Rust `123.44` (**6.79x**), Go `166.65` (**9.16x**), Node `316.25` (**17.39x**), Python/NumPy `42,033.09` (**2,310.95x**).
- **`hs` (`#1` overall):** Alien **`33.84`**, C `39.21` (**1.16x**), Rust `77.40` (**2.29x**), Go `83.14` (**2.46x**), Node `487.39` (**14.40x**), Python/NumPy `8,025.20` (**237.12x**).
- **`pack` (`#1` overall):** Alien **`27.64`**, C `62.59` (**2.26x**), Rust `76.77` (**2.78x**), Go `108.94` (**3.94x**), Node `219.15` (**7.93x**), Python/NumPy `28,288.31` (**1,023.30x**).

Alien sweeps **3/3 = 100% `#1`** across all 6 languages (`1.16x-6.08x` faster than GCC 15.2.1 `-O3` and `2.29x-6.79x` faster than Rust 1.99.1 `-C opt-level=3`) with identical FNV-1a solution fingerprints and repeatable iteration counts.
