# Chebyshev Polynomial & Spectral BVP Benchmark (`bench/cheb/`)

Pinned, interleaved six-language benchmark comparing Alien (`lib/num/cheb*.aln`, `-O2 --caps none --strict-types`) against standalone C11 (`-O3 -march=native -ffp-contract=off`, verified clean under ASan + UBSan + LSan), Rust (`-O -C target-cpu=native`), Go, Node V8, and Python/NumPy across three numerical workloads:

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

- **Pinned CPU 66 medians (7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean [`c_sanitizers: true`], all compiled & Python arms `med/min <= 1.135`, Node `complex` `1.159` disclosed, `1.40x` equal-suite geomean vs best native):** Alien sweeps **`#1` overall on 3/3 workloads** with exact quantized parity across all 6 arms:
  - **`real` (`#1` overall):** Alien **`5.97 ms`** beats C `6.18 ms` (**1.03x**), Go `6.40 ms` (**1.07x**), Rust `6.54 ms` (**1.09x**), Node `50.63 ms` (**8.48x**), and NumPy `90.48 ms` (**15.15x**).
  - **`complex` (`#1` overall):** Alien **`6.19 ms`** beats Rust `9.45 ms` (**1.53x**), C `12.68 ms` (**2.05x**), Go `12.77 ms` (**2.06x**), Node `76.03 ms` (**12.28x**), and NumPy `118.66 ms` (**19.17x**).
  - **`bvp` (`#1` overall):** Alien **`6.66 ms`** beats C `11.54 ms` (**1.73x**), Rust `11.57 ms` (**1.74x**), Go `16.74 ms` (**2.51x**), NumPy `97.67 ms` (**14.65x**), and Node `116.22 ms` (**17.44x**).
