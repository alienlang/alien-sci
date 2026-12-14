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

## Verified Results & Open Optimization Opportunities (`results.json`)

- **Pinned CPU 145 medians (6 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean):** Alien ranks `#1` overall on **2/3** workloads and sits within `2.4%` of Rust on `complex` (exact quantized parity across all 6 arms):
  - **`real` (`#1` overall):** Alien **`4.70 ms`** beats C `5.00 ms` (**1.06x**), Go `5.22 ms`, Rust `5.53 ms`, Node `51.58 ms`, and NumPy `89.41 ms` via AVX2 Clenshaw evaluation.
  - **`bvp` (`#1` overall):** Alien **`5.84 ms`** beats C `10.52 ms` (**1.80x**), Rust `10.76 ms` (**1.84x**), Go `15.95 ms`, NumPy `100.24 ms`, and Node `115.64 ms`.
  - **`complex` (`Active WIP` vs Rust):** Alien **`8.52 ms`** beats C `11.46 ms` (**1.35x**), Go `11.96 ms`, Node `70.80 ms`, and NumPy `114.78 ms`, trailing Rust `8.32 ms` by `2.4%`.
