# Six-Language Stochastic SDE & Gibson-Bruck SSA Benchmark (`bench/stoch/`)

Apples-to-apples head-to-head comparison of Alien's pure `--caps none --strict-types` stochastic simulation modules ([`lib/stoch_sde.aln`](../../lib/stoch_sde.aln), [`lib/stoch_ssa.aln`](../../lib/stoch_ssa.aln), [`lib/stoch.aln`](../../lib/stoch.aln)) against C11 (`clang -O3 -march=native -ffp-contract=off`), Rust (`-C opt-level=3 -C target-cpu=native`), Go, Node V8 (warmed in-process), and Python/NumPy (vectorized `uint64` Xoshiro256** + Ziggurat).

Every arm runs the exact same SplitMix64 stream seeding, Xoshiro256** PRNG, 256-layer 53-bit Ziggurat Gaussian tables, Cholesky factor, and integration/heap recurrences. Every round verifies exact quantized moment, median, event-count, and population checksum parity across all 6 languages before accepting any timing. Full machine-readable measurements are recorded in [`results.json`](results.json).

## Workloads

1. **`sde4d`**: 32,768 correlated 4-D mixed GBM/OU SDE paths x 200 steps (`dt = 0.005`, `T = 1.0`, Milstein), plus per-dimension two-pass mean, sample variance, and median (`q50`). Measured on 1 core and 8 cores (`pmap-vec`, `pthread`, `std::thread`, goroutines). Note: Alien's `sde4d` runs its specialized 4-D register-unrolled kernel; general dimensions `d != 1, 4` use the generic parametric loop (about 3x slower per coordinate-step).
2. **`ssa200`**: Gibson-Bruck Next-Reaction Method (`O(log M)` indexed binary min-heap + sparse dependency graph) on a 100-species, 200-reaction linear gene cascade for exactly 250,000 events.
3. **`oufpt`**: 65,536-path Ornstein-Uhlenbeck barrier-stopping first-passage Monte Carlo (`theta = 1.5`, `mu = 0.0`, `sigma = 1.0`, `barrier = 1.0`, `dt = 0.005`, `steps = 400`), computing hit count, hit probability, conditional mean/variance/median FPT, and censored mean. Measured on 1 core and 8 cores.

## Reproduction

```bash
PATH="$PWD/build:$PATH" ./bench/stoch/run.aln
```

Optional overrides: `ALIEN_BIN`, `ALIEN_CC` (defaults to `clang`, then `clang.par`, `gcc-15`, `gcc`), `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, `ALIEN_STOCH_CPU_1` (default `0`), `ALIEN_STOCH_CPU_8` (default `0-7`), `ALIEN_STOCH_ROUNDS` (default `5`), `ALIEN_STOCH_REPS` (default `3`), `ALIEN_STOCH_OUT_JSON` (default `bench/stoch/results.json`).

## Verified Results

Pinned CPUs `16` and `16-23` (4 physical cores with 2x SMT on an x86-64 EPYC host), 5 interleaved rotated rounds x best of 3 in-process iterations after warmup (load average 17.9 to 18.6). Compilers: `clang 23.1.3`, `rustc 1.100.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.14.10 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better):

- **`sde4d`:**
  - **Alien -O2 1c:** 129.66
  - **C -O3 1c (`clang`):** 98.12
  - **Rust 1c:** 88.76
  - **Go 1c:** 252.04
  - **Node V8:** 1434.19
  - **NumPy:** 1744.58
  - **Alien -O2 8c:** 31.04
  - **C -O3 8c (`clang`):** 35.22
  - **Rust 8c:** 23.78
  - **Go 8c:** 56.05
- **`ssa200`:**
  - **Alien -O2 1c:** 35.39
  - **C -O3 1c (`clang`):** 32.49
  - **Rust 1c:** 28.22
  - **Go 1c:** 26.78
  - **Node V8:** 47.75
  - **NumPy:** 806.98
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`clang`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** 131.27
  - **C -O3 1c (`clang`):** 126.27
  - **Rust 1c:** 124.33
  - **Go 1c:** 199.83
  - **Node V8:** 1135.75
  - **NumPy:** 1492.30
  - **Alien -O2 8c:** 32.16
  - **C -O3 8c (`clang`):** 19.85
  - **Rust 8c:** 17.85
  - **Go 8c:** 37.31

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary**:
  - With native unboxed `u64` SplitMix64/Xoshiro256**, integer Ziggurat `ki` table checks, branch-free 4-D GBM/OU Milstein stepping, 4-path interleaved OU stepping, and parallel column quantile reduction, Alien `-O2` beats Go on every SDE workload (`1.94x` on `sde4d` 1c, `1.81x` on `sde4d` 8c, `1.52x` on `oufpt` 1c, `1.16x` on `oufpt` 8c), beats `C -O3` on `sde4d` 8c (`1.13x`), beats Node V8 by `1.35x` to `11.1x`, and beats NumPy by `11.4x` to `22.8x`.
  - On `oufpt` 1c, Alien (`131.27 ms`) is within `4.0%` of `C -O3` (`126.27 ms`) and `5.6%` of Rust (`124.33 ms`), with bit-exact `serial == 1c == 8c` parity.
  - On `ssa200` 1c (`lib/stoch_ssa.aln`, not yet rewritten for native `u64` in this pass), Alien (`35.39 ms`) beats Node V8 (`47.75 ms`, `1.35x`) and NumPy (`806.98 ms`, `22.8x`) while trailing Go (`26.78 ms`, `1.32x`), Rust (`28.22 ms`, `1.25x`), and `C -O3` (`32.49 ms`, `1.09x`) due to heap/PRNG overhead in the Gibson-Bruck min-heap loop.
  - Open compiler optimization gaps remaining on `sde4d` 1c (`1.46x` vs Rust), `sde4d` 8c (`1.31x` vs Rust), and `oufpt` 8c (`1.80x` vs Rust) trace directly to three `zig-fill-1024` backend gaps: `#505` BCE does not hoist 2-back-edge loops (emitting a 6-instruction writable/bounds check per normal), register allocation spills `lo9` once per draw, and `xa-word-u64-peel-entry` peels only `block 0` loops (preventing fusing `u64` Xoshiro directly into `f64`-parameter SDE/OU loops).
