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

## Measured Results (CPU 116 / 116-119, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 116 (1 core) and CPUs 116-119 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all Alien arms `med/min <= 1.079`, max overall `1.091` on `bn` Rust; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **91.31 ms** (**1.07x** faster than Rust, **1.12x** faster than C, **1.74x** faster than Go; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 97.98 ms
  - **C -O3:** 102.22 ms
  - **Go:** 159.28 ms
  - **Node V8:** 334.01 ms
  - **Python/NumPy:** 797.63 ms
- **`bn` (200 exact queries on 20-node cascade; beats Rust, Active WIP vs C/Go on process wall time including ELF startup):**
  - **C -O3:** **5.90 ms**
  - **Go:** 6.28 ms
  - **Alien -O2:** 6.33 ms (beats Rust `6.53 ms`; `+7.3%` vs C / `+0.8%` vs Go including static ELF startup while validating the graph and using min-fill log-space elimination)
  - **Rust -O:** 6.53 ms
  - **Node V8:** 74.62 ms
  - **Python/NumPy:** 147.34 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core; beats Go, Active WIP vs Rust/C):**
  - **Rust -O:** **15.87 ms**
  - **C -O3:** 17.72 ms
  - **Alien -O2:** 20.67 ms (beats Go `20.75 ms`; Active WIP vs Rust/C)
  - **Go:** 20.75 ms
  - **Node V8:** 223.07 ms
  - **Python/NumPy:** 731.29 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; Active WIP vs Rust/C/Go):**
  - **Rust -O:** **9.47 ms**
  - **C -O3:** 10.19 ms
  - **Go:** 12.05 ms
  - **Alien -O2:** 14.93 ms (Active WIP vs Rust/C/Go)
  - **Node V8:** 203.39 ms
  - **Python/NumPy:** 348.95 ms

### Open Compiler Optimization Opportunities

- **HMC Box-Muller and ELF startup (`hmc1`, `hmc4`, `bn`, Active WIP):** Closing the remaining gap on `hmc1` (`20.67 ms` vs Rust `15.87 ms` / C `17.72 ms`), `hmc4` (`14.93 ms` vs Rust `9.47 ms` / C `10.19 ms` / Go `12.05 ms`), and `bn` (`6.33 ms` vs C `5.90` / Go `6.28 ms`) requires recovering `lib/mcmc_sampler.aln` HMC loop performance on AMD EPYC Genoa and reducing compiled ELF initialization work and worker-pool spawn/dispatch overhead on 4-chain parallel HMC.
- **Viterbi argmax vectorization (`hmm`):** `row-tree8!` and the linear normalization sweeps lower to 256-bit AVX2 (`vmulpd`/`vaddpd`), keeping `hmm` at `#1` overall (`91.31 ms` vs Rust `97.98 ms` and C `102.22 ms`); adding SIMD `vmaxpd` + argmax mask tracking for `vit-pair!` remains an active compiler opportunity.
