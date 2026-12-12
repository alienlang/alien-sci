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

Pinned CPUs `16` and `16-23` (x86-64 EPYC host), 5 interleaved rotated rounds x best of 3 in-process iterations after warmup (load average 11.2 to 13.5). Compilers: `gcc 15.2.1`, `rustc 1.100.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.14.10 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better):

- **`sde4d`:**
  - **Alien -O2 1c:** 126.32
  - **C -O3 1c (`gcc 15.2.1`):** 172.20
  - **Rust 1c:** 88.97
  - **Go 1c:** 251.94
  - **Node V8:** 1437.61
  - **NumPy:** 1736.67
  - **Alien -O2 8c:** 30.82
  - **C -O3 8c (`gcc 15.2.1`):** 42.34
  - **Rust 8c:** 23.76
  - **Go 8c:** 55.93
- **`ssa200`:**
  - **Alien -O2 1c:** 35.95
  - **C -O3 1c (`gcc 15.2.1`):** 26.87
  - **Rust 1c:** 28.31
  - **Go 1c:** 26.91
  - **Node V8:** 47.81
  - **NumPy:** 797.91
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** 121.14 (#1 across all 6 languages)
  - **C -O3 1c (`gcc 15.2.1`):** 139.87
  - **Rust 1c:** 124.17
  - **Go 1c:** 199.94
  - **Node V8:** 1135.75
  - **NumPy:** 1461.11
  - **Alien -O2 8c:** 25.19
  - **C -O3 8c (`gcc 15.2.1`):** 25.92
  - **Rust 8c:** 17.80
  - **Go 8c:** 37.17

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary and Active WIP**:
  - **`oufpt` 1c ranks `#1` across all 6 languages (`121.14 ms` vs Rust `124.17 ms`, GCC 15.2.1 C `139.87 ms`, Go `199.94 ms`, Node `1135.75 ms`, NumPy `1461.11 ms`):** zero-BigInt `i >= 2048` Ziggurat entry sentinel, two-half adaptive early-skip blocking (`ou-fpt-chunk4`), 12-bit packed hit tracking (`hpack` eliminating `z0..z3` stack spills), fast-path barrier guard, and single-pass `finalize-ou-fpt` cut `oufpt 1c` from `131.27 ms` to `121.14 ms` with bit-exact `serial == 1c == 8c` parity.
  - **`oufpt` 8c (`25.19 ms` vs C `25.92 ms`, Go `37.17 ms`; `Active WIP` vs Rust 8c `17.80 ms`):** improved from `32.16 ms` to `25.19 ms` (beating C and Go), while Rust 8c (`17.80 ms`) currently leads multicore throughput (`1.42x`, `Active WIP`).
  - **`sde4d` 1c (`126.32 ms` vs C `172.20 ms`, Go `251.94 ms`; Active WIP vs Rust `88.97 ms`) and 8c (`30.82 ms` vs C `42.34 ms`, Go `55.93 ms`; Active WIP vs Rust `23.76 ms`)**: zero-BigInt seeding (`sde4d-fill-first`) improved `sde4d` 1c from `129.66 ms` to `126.32 ms`. Remaining gap vs Rust traces to `zig-fill-1024` 2-back-edge `#505` BCE hoisting and fusing `u64` Xoshiro directly into `f64`-parameter SDE loops (Active WIP).
  - **`ssa200` 1c (`35.95 ms`; Active WIP vs C `26.87 ms`, Go `26.91 ms`, Rust `28.31 ms`)**: beats Node (`47.81 ms`) and NumPy (`797.91 ms`); native `u64` PRNG and indexed min-heap optimization in `lib/stoch_ssa.aln` is Active WIP.
