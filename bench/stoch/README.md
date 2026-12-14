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

Pinned CPUs `112` and `112-119` (x86-64 EPYC host), 5 interleaved rotated rounds x best of 3 in-process iterations after warmup. Compilers: `gcc 15.2.1`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better; note that `results.json` stores medians only without raw per-round sample arrays, so `med/min` ratios are not serialized in this schema):

- **`sde4d`:**
  - **Alien -O2 1c:** 91.40
  - **C -O3 1c (`gcc 15.2.1`):** 172.19
  - **Rust 1c:** 89.59
  - **Go 1c:** 252.23
  - **Node V8:** 1434.44
  - **NumPy:** 1871.90
  - **Alien -O2 8c:** **21.19** (`#1` across all 6 languages: `1.13x` Rust, `2.00x` C)
  - **C -O3 8c (`gcc 15.2.1`):** 42.29
  - **Rust 8c:** 23.88
  - **Go 8c:** 55.85
- **`ssa200`:**
  - **Alien -O2 1c:** **19.20** (`#1` across all 6 languages: `1.39x` Go, `1.40x` C, `1.48x` Rust)
  - **C -O3 1c (`gcc 15.2.1`):** 26.82
  - **Rust 1c:** 28.40
  - **Go 1c:** 26.69
  - **Node V8:** 47.68
  - **NumPy:** 834.22
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** **94.13** (`#1` across all 6 languages: `1.32x` Rust, `1.49x` C)
  - **C -O3 1c (`gcc 15.2.1`):** 140.32
  - **Rust 1c:** 124.40
  - **Go 1c:** 200.58
  - **Node V8:** 1140.21
  - **NumPy:** 1556.77
  - **Alien -O2 8c:** 21.14
  - **C -O3 8c (`gcc 15.2.1`):** 25.97
  - **Rust 8c:** 17.81
  - **Go 8c:** 37.10

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary and Active WIP**:
  - **`sde4d` 8c ranks `#1` across all 6 languages (`21.19 ms` vs Rust `23.88 ms`, GCC 15.2.1 C `42.29 ms`, Go `55.85 ms`):** zero-alloc `hi16` Ziggurat plus 8-core `pmap-vec` lead Rust by `1.13x` and C by `2.00x`, while `sde4d` 1c (`91.40 ms`, `Active WIP` vs Rust `89.59 ms`, `2.0%`) beats C by `1.88x`.
  - **`ssa200` 1c ranks `#1` across all 6 languages (`19.20 ms` vs Go `26.69 ms`, GCC 15.2.1 C `26.82 ms`, Rust `28.40 ms`, Node `47.68 ms`, NumPy `834.22 ms`):** native `u64` PRNG and indexed min-heap optimization in `lib/stoch_ssa.aln` place `ssa200` at `#1` overall (`1.39x` Go, `1.40x` C, `1.48x` Rust).
  - **`oufpt` 1c ranks `#1` across all 6 languages (`94.13 ms` vs Rust `124.40 ms`, GCC 15.2.1 C `140.32 ms`, Go `200.58 ms`, Node `1140.21 ms`, NumPy `1556.77 ms`):** AVX2 SoA OU-FPT and zero-alloc `hi16` Ziggurat lead Rust by `1.32x` and C by `1.49x` with bit-exact `serial == 1c == 8c` parity.
  - **`oufpt` 8c (`21.14 ms` vs C `25.97 ms`, Go `37.10 ms`; `Active WIP` vs Rust 8c `17.81 ms`):** beats C by `1.23x` and Go by `1.75x`, while Rust 8c (`17.81 ms`) leads multicore throughput (`Active WIP`).
