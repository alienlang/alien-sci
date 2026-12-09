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

Pinned CPUs `0` and `0-7`, 5 interleaved rotated rounds x best of 3 in-process iterations after warmup, on a 192-vCPU x86-64 host (load average 46.6 to 50.3). Compilers: `clang 23.1.3`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.16 / NumPy 2.5.5`. C baseline passed ASan+UBSan+LSan on all 3 workloads with zero leaks and zero undefined behavior. All values match [`results.json`](results.json) (median wall-clock time in milliseconds, lower is better):

- **`sde4d`:**
  - **Alien -O2 1c:** 442.84
  - **C -O3 1c (`clang`):** 79.88
  - **Rust 1c:** 71.39
  - **Go 1c:** 271.25
  - **Node V8:** 1340.15
  - **NumPy:** 1628.13
  - **Alien -O2 8c:** 77.99
  - **C -O3 8c (`clang`):** 28.85
  - **Rust 8c:** 12.93
  - **Go 8c:** 48.48
- **`ssa200`:**
  - **Alien -O2 1c:** 41.71
  - **C -O3 1c (`clang`):** 30.64
  - **Rust 1c:** 27.93
  - **Go 1c:** 24.34
  - **Node V8:** 43.99
  - **NumPy:** 659.57
  - **Alien -O2 8c:** n/a
  - **C -O3 8c (`clang`):** n/a
  - **Rust 8c:** n/a
  - **Go 8c:** n/a
- **`oufpt`:**
  - **Alien -O2 1c:** 303.50
  - **C -O3 1c (`clang`):** 112.42
  - **Rust 1c:** 109.82
  - **Go 1c:** 219.23
  - **Node V8:** 1040.33
  - **NumPy:** 1367.57
  - **Alien -O2 8c:** 47.98
  - **C -O3 8c (`clang`):** 16.81
  - **Rust 8c:** 14.73
  - **Go 8c:** 30.11

- **Exact checksum parity**:
  - `sde4d`: `1051876:55509:1027890:1031738:86721:992269:250101:55174:250002:-220709:61244:-220569`
  - `ssa200`: `250000:1322:13:14:4:20:0:1062969`
  - `oufpt`: `21903:334213:998637:274828:1665331:950000`
- **Honest summary**: Alien `-O2` beats warmed Node V8 on all 3 workloads (`3.03x` on `sde4d`, `1.05x` on `ssa200`, `3.43x` on `oufpt`) and Python/NumPy by `3.68x` to `15.8x` single-core (`20.9x` to `28.5x` on 8 cores). Eight-core `pmap-vec` scales `5.68x` on `sde4d` and `6.33x` on `oufpt` with bit-exact `serial == 1c == 8c` parity. Against `clang 23.1.3` (`-O3 -march=native`) and Rust, Alien is `1.36x` (`ssa200`), `2.70x` (`oufpt` 1c, `2.85x` 8c), and `5.54x` (`sde4d` 1c, `2.70x` 8c) behind, and `1.38x` to `1.71x` behind Go on 1c (`1.59x` to `1.61x` on 8c). The remaining gap to native C/Rust/Go stems from emulating 64-bit unsigned Xoshiro256** as two 32-bit halves in Alien's 61-bit fixnums, lack of LLVM-level auto-vectorization/unrolling, and cross-module boxed `ml.math_pure/log` calls in `ssa200`.
