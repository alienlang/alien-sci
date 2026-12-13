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

## Measured Results (CPU 148 / 148-151, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 148 (1 core) and CPUs 148-151 (4 cores), 9 interleaved rounds, end-to-end process wall medians in milliseconds (GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **88.15 ms** (unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 96.90 ms
  - **C -O3:** 101.04 ms
  - **Go:** 158.56 ms
  - **Node V8:** 328.45 ms
  - **Python/NumPy:** 790.08 ms
- **`bn` (200 exact queries on 20-node cascade; Rust `4.566 ms` and Alien `4.567 ms` tie at `4.57 ms`, with C `4.67 ms` within noise at `med/min = 1.185`):**
  - **Rust -O:** **4.57 ms** (`4.566 ms`)
  - **Alien -O2:** **4.57 ms** (`4.567 ms`)
  - **C -O3:** 4.67 ms (`min 3.94 ms`, `med/min = 1.185`)
  - **Go:** 4.72 ms
  - **Node V8:** 72.78 ms
  - **Python/NumPy:** 143.54 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, Active WIP vs Rust/C/Go):**
  - **Alien -O2:** 20.59 ms
  - **Rust -O:** 15.12 ms
  - **C -O3:** 15.89 ms
  - **Go:** 19.74 ms
  - **Node V8:** 222.09 ms
  - **Python/NumPy:** 733.50 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores, Active WIP vs Rust/C/Go):**
  - **Alien -O2:** 12.39 ms
  - **Rust -O:** 7.61 ms
  - **C -O3:** 8.30 ms
  - **Go:** 9.93 ms
  - **Node V8:** 198.99 ms
  - **Python/NumPy:** 343.23 ms

### Open Compiler Optimization Opportunities

- **HMC Box-Muller and ELF startup (`hmc1`, `hmc4`, Active WIP):** Closing the remaining gap on `hmc1` (`20.59 ms` vs Rust `15.12 ms`) and `hmc4` (`12.39 ms` vs Rust `7.61 ms`) requires reducing compiled ELF initialization work and inlining cross-module `log`/`cos` calls in Box-Muller momentum sampling.
- **Viterbi argmax vectorization (`hmm`):** `row-tree8!` and the linear normalization sweeps lower to 256-bit AVX2 (`vmulpd`/`vaddpd`), putting `hmm` at `#1` overall (`88.15 ms` vs Rust `96.90 ms` and C `101.04 ms`); adding SIMD `vmaxpd` + argmax mask tracking for `vit-pair!` remains an active compiler opportunity.
