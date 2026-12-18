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

## Measured Results (CPU 18 / 18-21, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to sibling-clean CPU 18 (1 core) and CPUs 18-21 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all 24 arms `med/min <= 1.122`, max Alien `1.106` on `hmc4`; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **91.37 ms** (**1.07x** faster than Rust, **1.11x** faster than C, **1.74x** faster than Go; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 98.04 ms
  - **C -O3:** 101.72 ms
  - **Go:** 158.94 ms
  - **Node V8:** 328.46 ms
  - **Python/NumPy:** 797.97 ms
- **`bn` (200 exact queries on 20-node cascade, `#1` overall):**
  - **Alien -O2:** **6.21 ms** (**1.03x** faster than C `6.37 ms`, **1.05x** Go `6.52 ms`, **1.06x** Rust `6.60 ms`, **13.06x** Node V8, **23.65x** Python; flat-slab VE in `lib/bayes_net.aln` while validating the graph and using min-fill log-space elimination)
  - **C -O3:** 6.37 ms
  - **Go:** 6.52 ms
  - **Rust -O:** 6.60 ms
  - **Node V8:** 81.08 ms
  - **Python/NumPy:** 146.86 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core; beats Go, `+0.5%` near-tie vs C, Active WIP vs Rust):**
  - **Rust -O:** **16.40 ms**
  - **C -O3:** 17.76 ms
  - **Alien -O2:** 17.85 ms (recovered `-13.6%` from `20.67 ms`; beats Go `20.92 ms` [`1.17x`], within `+0.5%` of C `-O3`, Active WIP vs Rust)
  - **Go:** 20.92 ms
  - **Node V8:** 219.46 ms
  - **Python/NumPy:** 733.00 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; Active WIP vs Rust/C/Go):**
  - **Rust -O:** **9.11 ms**
  - **C -O3:** 9.54 ms
  - **Go:** 11.63 ms
  - **Alien -O2:** 12.12 ms (recovered `-18.8%` from `14.93 ms`; Active WIP vs Rust/C/Go on end-to-end 4-core process wall time)
  - **Node V8:** 201.17 ms
  - **Python/NumPy:** 346.97 ms

### Open Compiler Optimization Opportunities

- **HMC Box-Muller and 4-core dispatch (`hmc1`, `hmc4`, Active WIP):** Closing the remaining gap on `hmc1` (`17.85 ms` vs Rust `16.40 ms`, near-tie with C `17.76 ms`) and `hmc4` (`12.12 ms` vs Rust `9.11 ms` / C `9.54 ms` / Go `11.63 ms`) requires further reducing HMC leapfrog/Box-Muller cost and compiled ELF startup + worker-pool spawn/dispatch overhead on 4-chain parallel HMC.
- **Viterbi argmax vectorization (`hmm`):** `row-tree8!` and the linear normalization sweeps lower to 256-bit AVX2 (`vmulpd`/`vaddpd`), keeping `hmm` at `#1` overall (`91.37 ms` vs Rust `98.04 ms` and C `101.72 ms`); adding SIMD `vmaxpd` + argmax mask tracking for `vit-pair!` remains an active compiler opportunity.
