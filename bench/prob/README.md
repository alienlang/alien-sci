# Probability inference benchmark

From the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU_BASE=0 ./bench/prob/run.aln
```

Choose a quiet host and four consecutive CPU IDs on distinct physical cores. The runner takes fresh-process end-to-end wall times, including startup but excluding compilation, and prints medians of five rotating/interleaved rounds. `ALIEN_BENCH_ROUNDS` overrides the round count. Set `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, or `ALIEN_SANITIZER_CC` to select executables. Python uses NumPy for the HMM only. C is built with `-O3 -march=native -ffp-contract=off`; its independent sanitizer build runs with address, undefined behavior, and leak checking before the benchmark.

- **`hmm`:** 50,000 observations, 32 states and eight categorical symbols; forward/backward smoothing and Viterbi. Compare log likelihood, winning log score, sampled state marginals, and the whole-path polynomial hash. No pair lattice: it would contain more than 33,554,432 lanes.
- **`bn`:** 200 singleton posterior queries with evidence on a 20-node binary cascade with periodic alarm colliders. Compare the aggregate marginal and evidence log mass. All arms eliminate factors; the reference arms use a fixed order and ordinary probabilities, while Alien validates the graph and uses min-fill and log-space arithmetic.
- **`hmc1` / `hmc4`:** 4 chains, 200 warmup + 5,000 retained draws per chain on a correlated 10D Gaussian, with five leapfrog steps per proposal. Compare each chain's acceptance count and weighted sum of all retained coordinates. Alien uses `pmap-vec` on both CPU masks; the reference arms use their serial loop or four workers, respectively.

Each real-valued checksum is multiplied by 100,000 and truncated toward zero. The benchmark requires identical quantized checksums across all available arms and CPU placements. The `prob` test suite separately compares full floating-point draw bits. Timings are implementation comparisons, not claims about package-level performance of Stan, hmmlearn or pgmpy.

## Measured Results (CPU 140 / 140-143, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 140 (1 core) and CPUs 140-143 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all 24 arms `med/min <= 1.120`, max Alien `1.078`; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads; **`1.26x` (`1.261x`)** `#1` equal-suite geomean vs best native, `3/4 #1` + `0.1%` near-tie on `hmc4`); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **54.13 ms** (**1.81x** faster than Rust, **1.89x** faster than C, **2.95x** faster than Go, **6.11x** Node V8, **14.97x** Python/NumPy; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 98.03 ms
  - **C -O3:** 102.32 ms
  - **Go:** 159.48 ms
  - **Node V8:** 330.96 ms
  - **Python/NumPy:** 810.44 ms
- **`bn` (200 exact queries on 20-node cascade, `#1` overall):**
  - **Alien -O2:** **5.60 ms** (**1.14x** faster than C `6.38 ms`, **1.14x** Go `6.40 ms`, **1.15x** Rust `6.47 ms`, **14.48x** Node V8, **26.78x** Python; flat-slab VE in `lib/bayes_net.aln` validating the graph and using min-fill log-space elimination)
  - **C -O3:** 6.38 ms
  - **Go:** 6.40 ms
  - **Rust -O:** 6.47 ms
  - **Node V8:** 81.15 ms
  - **Python/NumPy:** 150.03 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, `#1` overall):**
  - **Alien -O2:** **13.47 ms** (**1.23x** faster than Rust `16.52 ms`, **1.28x** faster than C `17.22 ms`, **1.53x** faster than Go `20.65 ms`, **17.41x** Node `234.50 ms`, **53.97x** Python `727.10 ms`)
  - **Rust -O:** 16.52 ms
  - **C -O3:** 17.22 ms
  - **Go:** 20.65 ms
  - **Node V8:** 234.50 ms
  - **Python/NumPy:** 727.10 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; `+0.1%` near-tie vs Rust, beats C/Go):**
  - **Rust -O:** **9.29 ms**
  - **Alien -O2:** 9.30 ms (beats C `9.31 ms` [`1.00x`], Go `11.62 ms` [**1.25x**], Node `207.25 ms` [**22.29x**], and Python `348.99 ms` [**37.53x**]; within `+0.1%` near-tie of Rust on end-to-end 4-core process wall time)
  - **C -O3:** 9.31 ms
  - **Go:** 11.62 ms
  - **Node V8:** 207.25 ms
  - **Python/NumPy:** 348.99 ms

### Notes

- Adaptive small-start nursery and zero-copy worker LOS transfer cut `hmc4` end-to-end 4-core process wall time from `14.12 ms` to `9.30 ms` (`-34.1%`), beating C (`9.31 ms`) and sitting within `+0.1%` (`0.01 ms`) of Rust (`9.29 ms`), while flipping `bn` (`5.60 ms`, `1.14x` C / `1.15x` Rust) `#1` and lifting suite geomean to `1.26x` vs best native (`0` rows `> 3%` behind).
