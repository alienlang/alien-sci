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

## Measured Results (CPU 48 / 48-51, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 48 (1 core) and CPUs 48-51 (4 cores), 5 interleaved rounds, end-to-end process wall medians in milliseconds (GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5; C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, Active WIP vs Rust):**
  - **Alien -O2:** 100.23 ms
  - **C -O3:** 100.09 ms
  - **Rust -O:** 95.09 ms
  - **Go:** 158.52 ms
  - **Node V8:** 317.71 ms
  - **Python/NumPy:** 795.45 ms
- **`bn` (200 exact queries on 20-node cascade, Active WIP vs C/Rust/Go):**
  - **Alien -O2:** 7.77 ms
  - **C -O3:** 5.61 ms
  - **Rust -O:** 5.52 ms
  - **Go:** 5.71 ms
  - **Node V8:** 68.99 ms
  - **Python/NumPy:** 151.64 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, Active WIP vs C/Rust/Go):**
  - **Alien -O2:** 25.78 ms
  - **C -O3:** 16.85 ms
  - **Rust -O:** 15.65 ms
  - **Go:** 19.47 ms
  - **Node V8:** 223.92 ms
  - **Python/NumPy:** 791.80 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores, Active WIP vs C/Rust/Go):**
  - **Alien -O2:** 15.03 ms
  - **C -O3:** 8.89 ms
  - **Rust -O:** 8.83 ms
  - **Go:** 11.03 ms
  - **Node V8:** 190.98 ms
  - **Python/NumPy:** 481.87 ms

### Open Compiler Optimization Opportunities

- **HMC Box-Muller and ELF startup (`hmc1`, `hmc4`, `bn`, Active WIP):** Moving `hmc1`/`hmc4` to `-O2` with 256-draw thread-local arena chunking and zero-spill `leap-inner!` cut `hmc1` from `36.95 ms -> 25.78 ms` and `hmc4` from `21.27 ms -> 15.03 ms`. Closing the remaining gap on `hmc1`/`hmc4` and `bn` requires reducing compiled ELF initialization work and inlining cross-module `log`/`cos` calls in Box-Muller momentum sampling.
- **HMM panel sweeps (`hmm`, Active WIP):** Reciprocal-scale normalization and 4-way unrolled sweeps brought `hmm` to parity with C (`100.23 ms` vs `100.09 ms`); reducing parameter-spill pressure in `tree8!` / `vit-pair!` will close the remaining 5% gap to Rust (`95.09 ms`).
