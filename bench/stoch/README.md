# Six-Language Stochastic SDE & Gibson-Bruck SSA Benchmark (`bench/stoch/`)

Apples-to-apples head-to-head comparison of Alien's pure `--caps none --strict-types` stochastic simulation modules ([`lib/stoch_sde.aln`](../../lib/stoch_sde.aln), [`lib/stoch_ssa.aln`](../../lib/stoch_ssa.aln), [`lib/stoch.aln`](../../lib/stoch.aln)) against C11 (`gcc 15.2.1 -O3 -march=native -ffp-contract=off`), Rust (`-C opt-level=3 -C target-cpu=native`), Go, Node V8 (warmed in-process), and Python/NumPy (vectorized `uint64` Xoshiro256** + Ziggurat).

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

Pinned CPUs `95` (1c) and `95,61,141,55,111,71,53,51` (8c) on an x86-64 EPYC host, 5 interleaved rotated rounds x best of 3 in-process iterations after warmup. Compilers: `gcc 15.2.1`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better; note that `results.json` stores medians only without raw per-round sample arrays, so `med/min` ratios are not serialized in this schema):

- **`sde4d`:**
  - **Alien -O2 1c:** **89.86** (`#1` by median, `1.003x` near-tie vs Rust `90.13 ms` with no sample array in JSON; `1.94x` C)
  - **C -O3 1c (`gcc 15.2.1`):** 173.91
  - **Rust 1c:** 90.13
  - **Go 1c:** 254.72
  - **Node V8:** 1449.54
  - **NumPy:** 1912.15
  - **Alien -O2 8c:** **15.55** (`#1` across all 6 languages: `1.45x` Rust, `3.21x` C)
  - **C -O3 8c (`gcc 15.2.1`):** 49.85
  - **Rust 8c:** 22.55
  - **Go 8c:** 50.15
- **`ssa200`:**
  - **Alien -O2 1c:** **19.68** (`#1` across all 6 languages: `1.36x` Go, `1.37x` C, `1.45x` Rust)
  - **C -O3 1c (`gcc 15.2.1`):** 27.03
  - **Rust 1c:** 28.55
  - **Go 1c:** 26.81
  - **Node V8:** 48.66
  - **NumPy:** 845.66
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** **91.61** (`#1` across all 6 languages: `1.35x` Rust, `1.53x` C)
  - **C -O3 1c (`gcc 15.2.1`):** 140.35
  - **Rust 1c:** 124.12
  - **Go 1c:** 200.57
  - **Node V8:** 1148.58
  - **NumPy:** 1664.70
  - **Alien -O2 8c:** 17.97 (Active WIP vs Rust 8c `16.82 ms`, `1.068x`; beats C `22.25 ms` by `1.24x` and Go `27.51 ms` by `1.53x`)
  - **C -O3 8c (`gcc 15.2.1`):** 22.25
  - **Rust 8c:** 16.82
  - **Go 8c:** 27.51

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary and Active WIP (4/5 `#1`):**
  - **`sde4d` 8c ranks `#1` across all 6 languages (`15.55 ms` vs Rust `22.55 ms` [1.45x] / C `49.85 ms` [3.21x]), and `sde4d` 1c leads by median (`89.86 ms` vs Rust `90.13 ms` [`1.003x` near-tie; no per-round sample array in JSON] / C `173.91 ms` [1.94x]).**
  - **`ssa200` 1c ranks `#1` across all 6 languages (`19.68 ms` vs Go `26.81 ms` [1.36x], C `27.03 ms` [1.37x], Rust `28.55 ms` [1.45x]).**
  - **`oufpt` 1c ranks `#1` across all 6 languages (`91.61 ms` vs Rust `124.12 ms` [1.35x], C `140.35 ms` [1.53x]).**
  - **`oufpt` 8c (`17.97 ms` vs C `22.25 ms`, Go `27.51 ms`; `Active WIP (optimization in progress)` vs Rust 8c `16.82 ms`):** beats C by `1.24x` and Go by `1.53x`, while closing the remaining `6.8%` gap vs Rust 8c (`< 16.82 ms`) is Active WIP.
