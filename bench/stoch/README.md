# Six-Language Stochastic SDE & Gibson-Bruck SSA Benchmark (`bench/stoch/`)

Apples-to-apples head-to-head comparison of Alien's pure `--caps none --strict-types` stochastic simulation modules ([`lib/series/stoch_sde.aln`](../../lib/series/stoch_sde.aln), [`lib/series/stoch_ssa.aln`](../../lib/series/stoch_ssa.aln), [`lib/series/stoch.aln`](../../lib/series/stoch.aln)) against C11 (`gcc 15.2.1 -O3 -march=native -ffp-contract=off`), Rust (`-C opt-level=3 -C target-cpu=native`), Go, Node V8 (warmed in-process), and Python/NumPy (vectorized `uint64` Xoshiro256** + Ziggurat).

Every arm runs the exact same SplitMix64 stream seeding, Xoshiro256** PRNG, 256-layer 53-bit Ziggurat Gaussian tables, Cholesky factor, and integration/heap recurrences. Every round verifies exact quantized moment, median, event-count, and population checksum parity across all 6 languages before accepting any timing. Full machine-readable measurements are recorded in [`results.json`](results.json).

## Workloads

1. **`sde4d`**: 32,768 correlated 4-D mixed GBM/OU SDE paths x 200 steps (`dt = 0.005`, `T = 1.0`, Milstein), plus per-dimension two-pass mean, sample variance, and median (`q50`). Measured on 1 core and 8 cores (`pmap-vec`, `pthread`, `std::thread`, goroutines). Note: Alien's `sde4d` runs its specialized 4-D register-unrolled kernel; general dimensions `d != 1, 4` use the generic parametric loop (about 3x slower per coordinate-step).
2. **`ssa200`**: Gibson-Bruck Next-Reaction Method (`O(log M)` indexed binary min-heap + sparse dependency graph) on a 100-species, 200-reaction linear gene cascade for exactly 250,000 events.
3. **`oufpt`**: 65,536-path Ornstein-Uhlenbeck barrier-stopping first-passage Monte Carlo (`theta = 1.5`, `mu = 0.0`, `sigma = 1.0`, `barrier = 1.0`, `dt = 0.005`, `steps = 400`), computing hit count, hit probability, conditional mean/variance/median FPT, and censored mean. Measured on 1 core and 8 cores.

## Reproduction

```bash
PATH="$PWD/build:$PATH" ./bench/stoch/run.aln
```

Optional overrides: `ALIEN_BIN`, `ALIEN_CC` (defaults to `clang`, then `gcc-15`, `gcc`), `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, `ALIEN_STOCH_CPU_1` (default `0`), `ALIEN_STOCH_CPU_8` (default `0-7`), `ALIEN_STOCH_ROUNDS` (default `5`), `ALIEN_STOCH_REPS` (default `3`), `ALIEN_STOCH_OUT_JSON` (default `bench/stoch/results.json`).

## Verified Results

Pinned CPUs `68` (1c) and `14,46,52,62,68,78,88,96` (8 distinct physical cores for 8c) on an x86-64 EPYC host, 5 interleaved rotated rounds x best of 3 in-process iterations after warmup. Compilers: `gcc 15.2.1`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better; note that `results.json` stores medians only without raw per-round sample arrays, so `med/min` ratios are not serialized in this schema):

- **`sde4d` (`#1` across all 6 languages on both 1c and 8c):**
  - **Alien -O2 1c:** **77.01** (`#1` across all 6 languages: **1.17x** Rust `89.94 ms`, **2.24x** C `172.25 ms`, **3.28x** Go)
  - **C -O3 1c (`gcc 15.2.1`):** 172.25
  - **Rust 1c:** 89.94
  - **Go 1c:** 252.57
  - **Node V8:** 1433.95
  - **NumPy:** 1841.94
  - **Alien -O2 8c:** **13.01** (`#1` across all 6 languages: **1.20x** Rust, **2.79x** C, **3.52x** Go)
  - **C -O3 8c (`gcc 15.2.1`):** 36.33
  - **Rust 8c:** 15.59
  - **Go 8c:** 45.81
- **`ssa200` (`#1` overall):**
  - **Alien -O2 1c:** **16.75** (`#1` across all 6 languages: **1.59x** Go, **1.60x** C, **1.69x** Rust)
  - **C -O3 1c (`gcc 15.2.1`):** 26.86
  - **Rust 1c:** 28.24
  - **Go 1c:** 26.69
  - **Node V8:** 47.86
  - **NumPy:** 833.50
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt` (`#1` on both 1c and 8c):**
  - **Alien -O2 1c:** **77.98** (`#1` across all 6 languages: **1.59x** Rust, **1.80x** C, **2.57x** Go)
  - **C -O3 1c (`gcc 15.2.1`):** 140.09
  - **Rust 1c:** 123.98
  - **Go 1c:** 200.20
  - **Node V8:** 1138.30
  - **NumPy:** 1556.66
  - **Alien -O2 8c:** **10.19** (`#1` across all 6 languages: **2.02x** C, **2.39x** Rust, **2.67x** Go)
  - **C -O3 8c (`gcc 15.2.1`):** 20.59
  - **Rust 8c:** 24.38
  - **Go 8c:** 27.24

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Summary (5/5 decisive `#1` across all 6 languages):**
  - **`sde4d` ranks `#1` on both 1c (`77.01 ms` vs Rust `89.94 ms` [`1.17x`] / C `172.25 ms` [`2.24x`]) and 8c (`13.01 ms` vs Rust `15.59 ms` [`1.20x`] / C `36.33 ms` [`2.79x`]).**
  - **`ssa200` 1c ranks `#1` across all 6 languages (`16.75 ms` vs Go `26.69 ms` [`1.59x`], C `26.86 ms` [`1.60x`], Rust `28.24 ms` [`1.69x`]).**
  - **`oufpt` ranks `#1` on both 1c (`77.98 ms` vs Rust `123.98 ms` [`1.59x`] / C `140.09 ms` [`1.80x`]) and 8c (`10.19 ms` vs C `20.59 ms` [`2.02x`] / Rust `24.38 ms` [`2.39x`]).**
