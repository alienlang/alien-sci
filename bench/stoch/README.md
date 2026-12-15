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

Pinned CPUs `68` (1c) and `14,46,52,62,68,78,88,96` (8 distinct physical cores for 8c) on an x86-64 EPYC host, 5 interleaved rotated rounds x best of 3 in-process iterations after warmup. Compilers: `gcc 15.2.1`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better; note that `results.json` stores medians only without raw per-round sample arrays, so `med/min` ratios are not serialized in this schema):

- **`sde4d` (`#1` on 8c; `#1` by median on 1c, near-tie vs Rust):**
  - **Alien -O2 1c:** **89.06** (`#1` by median: `1.02x` near-tie vs Rust `90.54 ms` with no per-round sample array in JSON; `1.94x` C)
  - **C -O3 1c (`gcc 15.2.1`):** 172.71
  - **Rust 1c:** 90.54
  - **Go 1c:** 253.31
  - **Node V8:** 1441.41
  - **NumPy:** 1844.31
  - **Alien -O2 8c:** **15.18** (`#1` across all 6 languages: `1.40x` Rust, `3.21x` C, `3.36x` Go)
  - **C -O3 8c (`gcc 15.2.1`):** 48.71
  - **Rust 8c:** 21.24
  - **Go 8c:** 51.02
- **`ssa200` (`#1` overall):**
  - **Alien -O2 1c:** **17.06** (`#1` across all 6 languages: `1.56x` Go, `1.57x` C, `1.66x` Rust)
  - **C -O3 1c (`gcc 15.2.1`):** 26.85
  - **Rust 1c:** 28.29
  - **Go 1c:** 26.67
  - **Node V8:** 48.02
  - **NumPy:** 831.30
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt` (`#1` on both 1c and 8c):**
  - **Alien -O2 1c:** **85.99** (`#1` across all 6 languages: `1.45x` Rust, `1.63x` C)
  - **C -O3 1c (`gcc 15.2.1`):** 140.37
  - **Rust 1c:** 124.28
  - **Go 1c:** 200.65
  - **Node V8:** 1142.54
  - **NumPy:** 1562.78
  - **Alien -O2 8c:** **11.46** (`#1` across all 6 languages: `1.46x` Rust, `1.81x` C, `2.37x` Go)
  - **C -O3 8c (`gcc 15.2.1`):** 20.77
  - **Rust 8c:** 16.78
  - **Go 8c:** 27.15

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Summary (5/5 `#1` by median across all 6 languages; 4/5 decisive wins + 1c `sde4d` near-tie vs Rust):**
  - **`sde4d` leads by median on 1c (`89.06 ms` vs Rust `90.54 ms` [`1.02x` near-tie; no per-round sample array in JSON] / C `172.71 ms` [`1.94x`]) and 8c (`15.18 ms` vs Rust `21.24 ms` [`1.40x`] / C `48.71 ms` [`3.21x`]).**
  - **`ssa200` 1c ranks `#1` across all 6 languages (`17.06 ms` vs Go `26.67 ms` [`1.56x`], C `26.85 ms` [`1.57x`], Rust `28.29 ms` [`1.66x`]).**
  - **`oufpt` ranks `#1` on both 1c (`85.99 ms` vs Rust `124.28 ms` [`1.45x`] / C `140.37 ms` [`1.63x`]) and 8c (`11.46 ms` vs Rust `16.78 ms` [`1.46x`] / C `20.77 ms` [`1.81x`]).**
