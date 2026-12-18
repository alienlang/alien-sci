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

## Measured Results (CPU 24 / 24-27, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to sibling-clean CPU 24 (1 core) and CPUs 24-27 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all 24 arms `med/min <= 1.139`, max Alien `1.090` on `hmc4`; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **89.61 ms** (**1.09x** faster than Rust, **1.13x** faster than C, **1.78x** faster than Go; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 97.39 ms
  - **C -O3:** 101.59 ms
  - **Go:** 159.23 ms
  - **Node V8:** 331.37 ms
  - **Python/NumPy:** 795.61 ms
- **`bn` (200 exact queries on 20-node cascade, `#1` overall):**
  - **Alien -O2:** **5.88 ms** (**1.05x** faster than Go `6.19 ms`, **1.11x** Rust `6.50 ms`, **1.11x** C `6.51 ms`, **13.13x** Node V8, **25.26x** Python; flat-slab VE in `lib/bayes_net.aln` while validating the graph and using min-fill log-space elimination)
  - **Go:** 6.19 ms
  - **Rust -O:** 6.50 ms
  - **C -O3:** 6.51 ms
  - **Node V8:** 77.20 ms
  - **Python/NumPy:** 148.47 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core; beats C `-O3` and Go, `+2.1%` near-tie vs Rust):**
  - **Rust -O:** **16.36 ms**
  - **Alien -O2:** 16.71 ms (beats C `-O3` `17.52 ms` [`1.05x`] and Go `20.62 ms` [`1.23x`]; within `+2.1%` of Rust `-O`)
  - **C -O3:** 17.52 ms
  - **Go:** 20.62 ms
  - **Node V8:** 227.70 ms
  - **Python/NumPy:** 727.07 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; beats Go, Active WIP vs C/Rust):**
  - **C -O3:** **9.09 ms**
  - **Rust -O:** 9.28 ms
  - **Alien -O2:** 11.70 ms (beats Go `11.80 ms` [`1.01x`]; Active WIP vs C/Rust on end-to-end 4-core process wall time)
  - **Go:** 11.80 ms
  - **Node V8:** 200.86 ms
  - **Python/NumPy:** 352.45 ms

### Open Compiler Optimization Opportunities

- **4-core HMC dispatch (`hmc4`, Active WIP):** `hmc1` (`16.71 ms`) now beats GCC 15.2.1 `-O3` (`17.52 ms`) and sits within `+2.1%` of Rust (`16.36 ms`), and `hmc4` (`11.70 ms`) beats Go (`11.80 ms`); closing the remaining gap on `hmc4` vs C (`9.09 ms`) and Rust (`9.28 ms`) requires further reducing end-to-end 4-core ELF startup and worker-pool dispatch overhead.
- **Viterbi argmax vectorization (`hmm`):** `row-tree8!` and the linear normalization sweeps lower to 256-bit AVX2 (`vmulpd`/`vaddpd`), keeping `hmm` at `#1` overall (`89.61 ms` vs Rust `97.39 ms` and C `101.59 ms`); adding SIMD `vmaxpd` + argmax mask tracking for `vit-pair!` remains an active compiler opportunity.
