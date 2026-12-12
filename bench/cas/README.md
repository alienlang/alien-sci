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

Latest CPU-72 GCC 15.2.1 kernel medians (`results.json`, C ASan+UBSan+LSan pass):

- **`w2`:** Alien **142.74 ms** (#1 vs Python 242.37 ms)
- **`w3`:** Alien **24.14 ms** (#1 vs Go 74.13 ms, Node 76.68 ms, Python 79.39 ms)
- **`w4`:** Alien **5.74 ms** (#1)
- **`w1`:** Alien **63.04 ms** (beats Python 139.89 ms, Node 145.16 ms, Go 258.42 ms; vs C 22.40 ms)

Open compiler optimization opportunities on `w1`:

- **Unboxed multi-limb BigInt scratch and inline 128-bit division:** `w1` spends most of its time in `decimal_core` heap-allocating intermediate BigInt values and calling `rt_divmod_big`. Stack-allocated/mutated limb buffers and a native 2-limb (`u128 / u64`) hardware `divq` fast path in the runtime would close the gap to C.
