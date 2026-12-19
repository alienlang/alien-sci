# Decimal, Rational, and Symbolic CAS Benchmark

Run from the repository root on Linux after building the compiler and tools (`make compiler tools`):

```sh
PATH="$PWD/build:$PATH" ./bench/cas/run.aln --cpu 72 --rounds 5 --reps 3 --out bench/cas/results.json
```

The runner pins every process to the chosen CPU (`--cpu`), rotates arm order across rounds, checks exact output SHA-256 agreement across all available arms before recording timings, and writes `results.json`. Set `ALIEN_CC`, `ALIEN_PYTHON_BIN`, `ALIEN_GO`, and `ALIEN_NODE_BIN` to override tool executables.

## Workloads

- **`w1` (decimal arithmetic):** Fixed-precision arbitrary-scale decimal reductions (`decimal_core` / `decimal_math`) compared against C, Python `decimal`, Node, and Go `math/big`.
- **`w2` (exact rational matrix solve):** Exact rational linear system solve (`rational_mat`) compared against Python `fractions`.
- **`w3` (symbolic CAS):** Symbolic differentiation, simplification, and polynomial expansion (`cas`) compared against Go, Node, and Python.
- **`w4` (symbolic polynomial algebra):** Symbolic univariate/multivariate polynomial operations (`cas_poly`).

## Verified Results (`results.json`, CPU 136, 7 Rounds x 3 Reps, 4/4 `#1`)

Pinned logical CPU `136` kernel medians (`results.json`, 7 interleaved rounds x 3 reps, GCC 15.2.1 `-O3` / Go 1.27.3 / Node v24.19.0 / Python 3.12.15 + SymPy 1.13.1, exact SHA-256 parity across all 13 arms, all arms `med/min <= 1.024`, max Alien `1.020`):

- **`w1` (`#1` overall):** Alien **18.01 ms** (**1.25x** faster than C `__int128` `22.43 ms`, **6.54x** Python `117.74 ms`, **8.11x** Node `146.03 ms`, **14.55x** Go `262.03 ms`) via 2-limb base-`10^18` `Dec` in `lib/decimal_core.aln`.
- **`w2` (`#1` overall):** Alien **146.93 ms** (**1.65x** faster than Python `241.93 ms`).
- **`w3` (`#1` overall):** Alien **25.24 ms** (**2.99x** faster than Go `75.36 ms`, **3.06x** Node `77.20 ms`, **3.42x** Python `86.34 ms`).
- **`w4` (`#1` overall):** Alien **2.44 ms** (**482.5x** faster than Python SymPy `1,178.54 ms`).
