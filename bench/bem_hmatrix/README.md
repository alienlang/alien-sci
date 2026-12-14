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

## Verified Results (`results.json`, CPU 160, 5 Rounds, GCC 15.2.1, C ASan+UBSan+LSan Pass)

Alien ranks **`#1` overall** on **2/3** workloads (all-arm worst `med/min <= 1.082`, exact quantized checksum parity):

- **Solve (256 panels + 200 interior targets, `#1` overall):** Alien **`3.94 ms`** beats C `5.68 ms` (**1.44x**), Rust `5.95 ms` (**1.51x**), Go `11.32 ms` (**2.87x**), Node `14.90 ms` (**3.78x**), and NumPy `606.09 ms` (**153.83x**).
- **Matvec (50 vectors, `#1` overall):** Alien **`3.43 ms`** beats C `4.07 ms` (**1.19x**), Rust `4.35 ms` (**1.27x**), Go `8.26 ms` (**2.41x**), Node `12.16 ms` (**3.55x**), and NumPy `401.41 ms` (**117.03x**).
- **Build (1,024 panels ACA, `Active WIP` vs C):** Alien **`7.23 ms`** beats Rust `7.25 ms` (**1.003x**), Go `11.26 ms` (**1.56x**), Node `15.89 ms` (**2.20x**), and NumPy `269.23 ms` (**37.24x**), while trailing C `5.68 ms` (`1.27x`, `Active WIP`).
