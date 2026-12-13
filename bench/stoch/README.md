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

Pinned CPUs `150` and `150-157` (x86-64 EPYC host), 5 interleaved rotated rounds x best of 3 in-process iterations after warmup. Compilers: `gcc 15.2.1`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better):

- **`sde4d`:**
  - **Alien -O2 1c:** 126.68
  - **C -O3 1c (`gcc 15.2.1`):** 173.64
  - **Rust 1c:** 90.12
  - **Go 1c:** 253.17
  - **Node V8:** 1442.08
  - **NumPy:** 1930.17
  - **Alien -O2 8c:** 30.77
  - **C -O3 8c (`gcc 15.2.1`):** 42.75
  - **Rust 8c:** 24.17
  - **Go 8c:** 56.11
- **`ssa200`:**
  - **Alien -O2 1c:** **19.78** (`#1` across all 6 languages: `1.35x` Go, `1.36x` C, `1.44x` Rust)
  - **C -O3 1c (`gcc 15.2.1`):** 26.93
  - **Rust 1c:** 28.39
  - **Go 1c:** 26.78
  - **Node V8:** 48.01
  - **NumPy:** 847.22
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** **121.33** (`#1` across all 6 languages)
  - **C -O3 1c (`gcc 15.2.1`):** 139.98
  - **Rust 1c:** 124.20
  - **Go 1c:** 199.88
  - **Node V8:** 1157.11
  - **NumPy:** 1650.02
  - **Alien -O2 8c:** 25.35
  - **C -O3 8c (`gcc 15.2.1`):** 26.00
  - **Rust 8c:** 17.88
  - **Go 8c:** 37.38

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary and Active WIP**:
  - **`ssa200` 1c ranks `#1` across all 6 languages (`19.78 ms` vs Go `26.78 ms`, GCC 15.2.1 C `26.93 ms`, Rust `28.39 ms`, Node `48.01 ms`, NumPy `847.22 ms`):** native `u64` PRNG and indexed min-heap optimization in `lib/stoch_ssa.aln` place `ssa200` at `#1` overall (`1.35x` Go, `1.36x` C, `1.44x` Rust).
  - **`oufpt` 1c ranks `#1` across all 6 languages (`121.33 ms` vs Rust `124.20 ms`, GCC 15.2.1 C `139.98 ms`, Go `199.88 ms`, Node `1157.11 ms`, NumPy `1650.02 ms`):** zero-BigInt `i >= 2048` Ziggurat entry sentinel, two-half adaptive early-skip blocking (`ou-fpt-chunk4`), 12-bit packed hit tracking (`hpack`), fast-path barrier guard, and single-pass `finalize-ou-fpt` preserve bit-exact `serial == 1c == 8c` parity.
  - **`oufpt` 8c (`25.35 ms` vs C `26.00 ms`, Go `37.38 ms`; `Active WIP` vs Rust 8c `17.88 ms`):** beats C and Go while Rust 8c (`17.88 ms`) leads multicore throughput (`1.42x`, `Active WIP`).
  - **`sde4d` 1c (`126.68 ms` vs C `173.64 ms`, Go `253.17 ms`; Active WIP vs Rust `90.12 ms`) and 8c (`30.77 ms` vs C `42.75 ms`, Go `56.11 ms`; Active WIP vs Rust `24.17 ms`)**: beats GCC `-O3` by `1.37x-1.39x`; remaining gap vs Rust traces to `zig-fill-1024` 2-back-edge `#505` BCE hoisting and fusing `u64` Xoshiro directly into `f64`-parameter SDE loops (Active WIP).
