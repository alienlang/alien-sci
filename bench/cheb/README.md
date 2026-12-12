# Chebyshev Polynomial & Spectral BVP Benchmark (`bench/cheb/`)

Pinned, interleaved six-language benchmark comparing Alien (`lib/cheb*.aln`, `-O2 --caps none --strict-types`) against standalone C11 (`-O3 -march=native -ffp-contract=off`, verified clean under ASan + UBSan + LSan), Rust (`-O -C target-cpu=native`), Go, Node V8, and Python/NumPy across three numerical workloads:

- **`real`:** 100 adaptive Chebyshev interpolants, Clenshaw-Curtis quadratures, and real root-finding sweeps over oscillatory and steep test functions.
- **`complex`:** Complex contour Chebyshev approximation, derivative evaluation, and pole-free spectral transforms.
- **`bvp`:** Second-order spectral boundary-value problems solved via ultraspherical Chebyshev collocation and dense linear solves.

## Reproducing

Run from the repository root with `build/` on `PATH`:

```sh
ALIEN_BENCH_CPU=40 ALIEN_BENCH_ROUNDS=5 ALIEN_OUT_JSON=bench/cheb/results.json ./bench/cheb/run.aln
```

Optional overrides: `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, `ALIEN_OUT_JSON`.

## Open Compiler Optimization Opportunities

- The runner measures full process wall time (including ELF startup, fixture construction, solving, and checksum validation). On `bvp`, Alien ranks #1 (`6.49 ms` vs C `11.05 ms` and Rust `11.18 ms`), and on `complex` Alien beats C (`8.57 ms` vs `11.65 ms`) and Go (`11.86 ms`).
- On `real`, ~2.0 ms of Alien's `6.77 ms` wall time is fixed ELF startup and runtime initialization overhead compared to ~1.1 ms for C (`5.29 ms`), alongside scalar Clenshaw evaluation loops that are candidates for future SIMD vectorization and countdown bounds-check elimination.
