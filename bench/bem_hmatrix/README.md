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

## Verified Results (`results.json`, CPU 0, 5 Rounds, GCC 15.2.1, Clang C ASan+UBSan+LSan Pass)

Alien ranks **`#1` overall** on **2/3** workloads and beats Rust on all 3/3 (all-arm worst `med/min <= 1.145`, exact quantized checksum parity):

- **Solve (256 panels + 200 interior targets, `#1` overall):** Alien **`3.41 ms`** beats C `6.67 ms` (**1.96x**), Rust `6.84 ms` (**2.01x**), Go `12.70 ms` (**3.73x**), Node `17.86 ms` (**5.24x**), and NumPy `755.60 ms` (**221.8x**).
- **Matvec (50 vectors, `#1` overall):** Alien **`4.01 ms`** beats C `4.53 ms` (**1.13x**), Rust `4.84 ms` (**1.21x**), Go `9.81 ms` (**2.45x**), Node `15.01 ms` (**3.75x**), and NumPy `501.34 ms` (**125.1x**).
- **Build (1,024 panels ACA, `Active WIP (optimization in progress)` vs C):** Alien **`8.79 ms`** beats Rust `9.16 ms` (**1.04x**), Go `14.23 ms` (**1.62x**), Node `21.21 ms` (**2.41x**), and NumPy `332.71 ms` (**37.9x**), while trailing C `7.17 ms` (`1.23x`, `Active WIP`).
