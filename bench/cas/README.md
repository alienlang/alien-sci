# Decimal, Rational, and Symbolic CAS Benchmark

Run from the repository root on Linux after building the compiler and tools (`make compiler tools`):

```sh
PATH="$PWD/build:$PATH" ./bench/cas/run.aln --cpu 72 --rounds 5 --reps 3 --out bench/cas/results.json
```

The runner pins every process to the chosen CPU (`--cpu`), rotates arm order across rounds, checks exact output SHA-256 agreement across all available arms before recording timings, and writes `results.json`. Set `ALIEN_CC`, `ALIEN_PYTHON_BIN`, `ALIEN_GO`, and `ALIEN_NODE_BIN` to override tool executables.

## Workloads

- **`w1` (decimal arithmetic):** Fixed-precision arbitrary-scale decimal reductions (`num.decimal_core` / `num.decimal_math`) compared against C, Python `decimal`, Node, and Go `math/big`.
- **`w2` (exact rational matrix solve):** Exact rational linear system solve (`num.rational_mat`) compared against Python `fractions`.
- **`w3` (symbolic CAS):** Symbolic differentiation, simplification, and polynomial expansion (`num.cas`) compared against Go, Node, and Python.
- **`w4` (symbolic polynomial algebra):** Symbolic univariate/multivariate polynomial operations (`num.cas_poly`).

## Verified Sweep (`results.json`, CPU 140, 7 Rounds x 3 Reps, 4/4 `#1`, Clang 21.1.0 C ASan+UBSan+LSan PASS)

Pinned logical CPU `140` kernel medians (`results.json`, 7 interleaved rounds x 3 reps, GCC 15.2.1 `-O3` / Go 1.27.3 / Node v24.19.0 / Python 3.12.15 + SymPy 1.13.1, `baseline.c` verified clean under Clang 21.1.0 ASan+UBSan+LSan, exact SHA-256 parity across all 13 arms, all arms `med/min <= 1.026`, max Alien `1.019`, **`2.40x` (`2.404x`)** native geomean on `w1`/`w3`):

- **`w1` (`#1` overall):** Alien **17.52 ms** (**1.28x** faster than C `__int128` `22.39 ms`, **6.72x** Python `117.73 ms`, **8.24x** Node `144.42 ms`, **14.79x** Go `259.16 ms`) via 2-limb base-`10^18` `Dec` in `lib/num/decimal_core.aln`.
- **`w2` (`#1` overall):** Alien **34.28 ms** (**7.06x** faster than Python `241.96 ms`).
- **`w3` (`#1` overall):** Alien **16.21 ms** (**4.52x** faster than Go `73.34 ms`, **4.72x** Node `76.48 ms`, **5.16x** Python `83.63 ms`).
- **`w4` (`#1` overall):** Alien **2.50 ms** (**471.29x** faster than Python SymPy `1,180.57 ms`).
