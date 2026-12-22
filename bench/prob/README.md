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

## Measured Results (CPU 156 / 156-159, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 156 (1 core) and CPUs 156-159 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all 4 Alien arms `med/min <= 1.141`, max Alien `1.141`; `bn` C `1.160`, `hmc4` Python `1.193`, Rust `1.345`, and Go `1.370` disclosed; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 23.1.3 C ASan+UBSan+LSan clean on all 4 workloads; **`1.30x` (`1.298x`)** `#1` equal-suite geomean vs best native, **`4/4 #1`** sweep); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **47.95 ms** (**1.69x** faster than C, **1.73x** faster than Rust, **2.79x** faster than Go, **12.18x** Node V8, **14.90x** Python/NumPy; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **C -O3:** 80.93 ms
  - **Rust -O:** 83.06 ms
  - **Go:** 133.89 ms
  - **Node V8:** 584.19 ms
  - **Python/NumPy:** 714.40 ms
- **`bn` (200 exact queries on 20-node cascade, `#1` overall):**
  - **Alien -O2:** **5.37 ms** (**1.17x** faster than Rust `6.29 ms`, **1.17x** Go `6.31 ms`, **1.18x** C `6.33 ms`, **24.71x** Python, **70.94x** Node V8; flat-slab VE in `lib/stats/bayes_net.aln` validating the graph and using min-fill log-space elimination)
  - **Rust -O:** 6.29 ms
  - **Go:** 6.31 ms
  - **C -O3:** 6.33 ms
  - **Python/NumPy:** 132.75 ms
  - **Node V8:** 381.04 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, `#1` overall):**
  - **Alien -O2:** **11.88 ms** (**1.33x** faster than Rust `15.84 ms`, **1.41x** faster than C `16.73 ms`, **1.77x** faster than Go `20.98 ms`, **43.83x** Node `520.54 ms`, **56.08x** Python `665.96 ms`)
  - **Rust -O:** 15.84 ms
  - **C -O3:** 16.73 ms
  - **Go:** 20.98 ms
  - **Node V8:** 520.54 ms
  - **Python/NumPy:** 665.96 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores, `#1` overall):**
  - **Alien -O2:** **8.76 ms** (**1.08x** faster than C `9.44 ms`, **1.24x** faster than Rust `10.87 ms`, **1.44x** faster than Go `12.58 ms`, **32.16x** Python `281.88 ms`, **58.76x** Node `515.05 ms`)
  - **C -O3:** 9.44 ms
  - **Rust -O:** 10.87 ms
  - **Go:** 12.58 ms
  - **Python/NumPy:** 281.88 ms
  - **Node V8:** 515.05 ms

### Notes

- Adaptive small-start nursery and zero-copy worker LOS transfer bring `hmc4` to `8.76 ms` (`1.08x` faster than C `9.44 ms` and `1.24x` faster than Rust `10.87 ms`) while keeping `bn` (`5.37 ms`, `1.17x` Rust / `1.18x` C), `hmc1` (`11.88 ms`, `1.33x` Rust), and `hmm` (`47.95 ms`, `1.69x` C) `#1`, lifting the suite to a `4/4 #1` sweep at `1.30x` (`1.298x`) geomean vs best native.
