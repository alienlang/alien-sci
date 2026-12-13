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

## Current Results and Open Compiler Optimization Opportunities

Latest CPU-140 kernel medians (`results.json`, 5 rounds, GCC 11.5.0 / Go 1.27.3 / Node v24.19.0 / Python 3.9.25, exact SHA-256 parity across all available arms):

- **`w2`:** Alien **142.26 ms** (#1 vs Python `219.15 ms`, 1.54x faster)
- **`w3`:** Alien **23.73 ms** (#1 vs Go `73.91 ms` 3.11x, Node `77.91 ms` 3.28x, Python `221.72 ms` 9.34x)
- **`w4`:** Alien **2.52 ms** (#1; Python SymPy arm skipped when SymPy is absent)
- **`w1`:** Alien **65.00 ms** (beats Python `125.28 ms` 1.93x, Node `150.62 ms` 2.32x, Go `271.99 ms` 4.18x; vs fixed-width C `__int128` `22.33 ms`)

Open compiler optimization opportunities on `w1`:

- **Unboxed multi-limb BigInt scratch and inline 128-bit division:** `w1` spends most of its time in `decimal_core` heap-allocating intermediate BigInt values and calling `rt_divmod_big`. Stack-allocated/mutated limb buffers and a native 2-limb (`u128 / u64`) hardware `divq` fast path in the runtime would close the gap to C.
