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

## Measured Results (CPU 20 / 20-23, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 20 (1 core) and CPUs 20-23 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (compiled arms `med/min <= 1.127`, Alien `<= 1.048`; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.16 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **71.79 ms** (**1.34x** faster than Rust, **1.40x** faster than C, **2.20x** faster than Go; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 96.06 ms
  - **C -O3:** 100.43 ms
  - **Go:** 158.10 ms
  - **Node V8:** 324.40 ms
  - **Python/NumPy:** 813.43 ms
- **`bn` (200 exact queries on 20-node cascade; beats Rust, Active WIP vs C/Go on process wall time including ELF startup):**
  - **C -O3:** **4.84 ms**
  - **Go:** 4.91 ms
  - **Alien -O2:** 5.07 ms (beats Rust `5.15 ms`; `+4.9%` vs C / `+3.4%` vs Go including static ELF startup while validating the graph and using min-fill log-space elimination)
  - **Rust -O:** 5.15 ms
  - **Node V8:** 81.00 ms
  - **Python/NumPy:** 164.40 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core; beats C and Go, Active WIP vs Rust):**
  - **Rust -O:** **14.50 ms**
  - **Alien -O2:** 15.52 ms (beats C **1.02x** and Go **1.24x**; `+7.0%` vs Rust)
  - **C -O3:** 15.90 ms
  - **Go:** 19.28 ms
  - **Node V8:** 228.94 ms
  - **Python/NumPy:** 818.92 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; beats Go, Active WIP vs Rust/C):**
  - **Rust -O:** **7.97 ms**
  - **C -O3:** 8.07 ms
  - **Alien -O2:** 10.18 ms (beats Go **1.07x**; Active WIP vs Rust/C)
  - **Go:** 10.84 ms
  - **Node V8:** 202.57 ms
  - **Python/NumPy:** 407.69 ms

### Open Compiler Optimization Opportunities

- **HMC Box-Muller and ELF startup (`hmc1`, `hmc4`, `bn`, Active WIP):** Closing the remaining gap on `hmc1` (`15.52 ms` vs Rust `14.50 ms`), `hmc4` (`10.18 ms` vs Rust `7.97 ms` / C `8.07 ms`), and `bn` (`5.07 ms` vs C `4.84` / Go `4.91 ms`) requires reducing compiled ELF initialization work and worker-pool spawn/dispatch overhead on 4-chain parallel HMC.
- **Viterbi argmax vectorization (`hmm`):** `row-tree8!` and the linear normalization sweeps lower to 256-bit AVX2 (`vmulpd`/`vaddpd`), putting `hmm` at `#1` overall (`71.79 ms` vs Rust `96.06 ms` and C `100.43 ms`); adding SIMD `vmaxpd` + argmax mask tracking for `vit-pair!` remains an active compiler opportunity.
