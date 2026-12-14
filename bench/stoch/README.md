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

Pinned CPUs `128` and `128-135` (x86-64 EPYC host), 5 interleaved rotated rounds x best of 3 in-process iterations after warmup. Compilers: `gcc 15.2.1`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan under `clang 21.1.0` on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better; note that `results.json` stores medians only without raw per-round sample arrays, so `med/min` ratios are not serialized in this schema):

- **`sde4d`:**
  - **Alien -O2 1c:** 106.10
  - **C -O3 1c (`gcc 15.2.1`):** 172.28
  - **Rust 1c:** 89.68
  - **Go 1c:** 253.08
  - **Node V8:** 1450.73
  - **NumPy:** 1865.29
  - **Alien -O2 8c:** 25.60
  - **C -O3 8c (`gcc 15.2.1`):** 42.64
  - **Rust 8c:** 24.27
  - **Go 8c:** 56.16
- **`ssa200`:**
  - **Alien -O2 1c:** **19.29** (`#1` across all 6 languages: `1.39x` Go, `1.39x` C, `1.47x` Rust)
  - **C -O3 1c (`gcc 15.2.1`):** 26.84
  - **Rust 1c:** 28.27
  - **Go 1c:** 26.72
  - **Node V8:** 48.00
  - **NumPy:** 837.54
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`gcc 15.2.1`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** **103.82** (`#1` across all 6 languages: `1.20x` Rust, `1.35x` C)
  - **C -O3 1c (`gcc 15.2.1`):** 140.24
  - **Rust 1c:** 124.41
  - **Go 1c:** 201.33
  - **Node V8:** 1145.83
  - **NumPy:** 1644.19
  - **Alien -O2 8c:** 29.99
  - **C -O3 8c (`gcc 15.2.1`):** 26.30
  - **Rust 8c:** 18.19
  - **Go 8c:** 37.21

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary and Active WIP**:
  - **`ssa200` 1c ranks `#1` across all 6 languages (`19.29 ms` vs Go `26.72 ms`, GCC 15.2.1 C `26.84 ms`, Rust `28.27 ms`, Node `48.00 ms`, NumPy `837.54 ms`):** native `u64` PRNG and indexed min-heap optimization in `lib/stoch_ssa.aln` place `ssa200` at `#1` overall (`1.39x` Go, `1.39x` C, `1.47x` Rust).
  - **`oufpt` 1c ranks `#1` across all 6 languages (`103.82 ms` vs Rust `124.41 ms`, GCC 15.2.1 C `140.24 ms`, Go `201.33 ms`, Node `1145.83 ms`, NumPy `1644.19 ms`):** AVX2 SoA OU-FPT and zero-BigInt Ziggurat blocking lead Rust by `1.20x` and C by `1.35x` with bit-exact `serial == 1c == 8c` parity.
  - **`oufpt` 8c (`29.99 ms` vs Go `37.21 ms`; `Active WIP` vs Rust 8c `18.19 ms`, C 8c `26.30 ms`):** beats Go while Rust 8c (`18.19 ms`) and C 8c (`26.30 ms`) lead multicore throughput (`Active WIP`).
  - **`sde4d` 1c (`106.10 ms` vs C `172.28 ms`, Go `253.08 ms`; Active WIP vs Rust `89.68 ms`) and 8c (`25.60 ms` vs C `42.64 ms`, Go `56.16 ms`; Active WIP vs Rust `24.27 ms`)**: beats GCC `-O3` by `1.62x-1.67x`; remaining gap vs Rust (`1.18x` 1c, `1.055x` 8c) is `Active WIP`.
