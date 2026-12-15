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

## Verified Results (`results.json`, 3/3 `#1` Clean Sweep)

- **Pinned CPU 118 medians (7 rounds on `0ea307e1e6`, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, C ASan+UBSan+LSan clean [`c_sanitizers: true`], all arms `med/min <= 1.140`):** Alien sweeps **`#1` overall on 3/3 workloads** with exact quantized parity across all 6 arms:
  - **`real` (`#1` overall):** Alien **`5.31 ms`** beats Rust `5.69 ms` (**1.07x**), C `5.70 ms` (**1.07x**), Go `6.08 ms` (**1.14x**), Node `61.06 ms`, and NumPy `113.29 ms` via AVX2 Clenshaw evaluation.
  - **`complex` (`#1` overall):** Alien **`6.73 ms`** beats Rust `8.16 ms` (**1.21x**), C `11.35 ms` (**1.69x**), Go `11.59 ms` (**1.72x**), Node `72.37 ms`, and NumPy `114.24 ms` via optimized Aberth `poly_roots` iteration.
  - **`bvp` (`#1` overall):** Alien **`5.51 ms`** beats Rust `9.80 ms` (**1.78x**), C `10.12 ms` (**1.84x**), Go `15.13 ms` (**2.75x**), NumPy `92.91 ms`, and Node `114.00 ms`.
