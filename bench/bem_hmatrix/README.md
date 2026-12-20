# Boundary element and hierarchical matrix benchmark

Run from the repository root after building the native tools:

```sh
PATH="$PWD/build:$PATH" ./bench/bem_hmatrix/run.aln
```

The runner pins each process to `ALIEN_BENCH_CPU_BASE` (default `0`), rotates language order, and records all samples, medians and uptime in [`results.json`](results.json). Use `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, or `ALIEN_PYTHON_BIN` to select tools, `ALIEN_BEM_ROUNDS` to change the default five rounds, and `ALIEN_BEM_RESULTS` to select an output path. Python needs NumPy; native and script arms use one compute thread.

- **Build:** 1,024 dyadic centers on equal straight panels, using the exact integrated 2D Laplace single-layer kernel. All arms use median block splits, bounding-box admissibility (`eta=1`), partially pivoted ACA (`eps=1e-8`, leaf size `16`, max rank `32`), a Frobenius certificate, and exact dense fallback. This measures ACA alone, without optional SVD. The fixture is already in spatial-median order; the reference implementations exploit that order. Alien exercises its general checked public builder.
- **Matvec:** 50 distinct input vectors at the same size. Each arm applies dense leaves and rank-major factors directly; no arm expands the H-matrix. Alien shares public validation across a packed batch. Node performs 500 untimed matvec calls before timing and 10 warmups each for build and solve (two for the other arms).
- **Solve:** 256 constant panels on a square, exact double-layer assembly, left-looking partial-pivot LU, and 200 separate interior potential and Cartesian gradient evaluations. All arms use the same separated points and harmonic boundary data, with a bounded square-root fast path and an exponent-safe hypot fallback.

C, Rust, Go, Node and NumPy are native binary64 comparison implementations for the fixed, trusted fixtures; they do not implement the full input-validation API. NumPy uses packed dots and reductions. The timer excludes fixture setup, process startup, and final checksum computation. Three quantized reductions cover every lane of the build matvec, the last repeated matvec, and all 600 solve outputs respectively. The runner writes results only if every arm and every round agrees and C passes AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer.

## Verified Results (`results.json`, CPU 68, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **`#1` overall on 3/3 workloads** (`1.62x` equal-suite geomean vs best native, all 18 arms `med/min <= 1.057`, max Alien `1.044`, exact quantized checksum parity):

- **Solve (256 panels + 200 interior targets, `#1` overall):** Alien **`2.797 ms`** beats C `5.520 ms` (**1.97x**), Rust `5.880 ms` (**2.10x**), Go `10.873 ms` (**3.89x**), Node `14.004 ms` (**5.01x**), and NumPy `602.333 ms` (**215.38x**).
- **Build (1,024 panels ACA, `#1` overall):** Alien **`3.025 ms`** beats C `5.598 ms` (**1.85x**), Rust `7.184 ms` (**2.37x**), Go `11.013 ms` (**3.64x**), Node `15.607 ms` (**5.16x**), and NumPy `265.861 ms` (**87.88x**).
- **Matvec (50 vectors, `#1` overall):** Alien **`3.502 ms`** beats C `4.070 ms` (**1.16x**), Rust `4.320 ms` (**1.23x**), Go `8.017 ms` (**2.29x**), Node `12.062 ms` (**3.44x**), and NumPy `396.527 ms` (**113.24x**).
