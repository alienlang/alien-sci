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

## Measured Results (CPU 64 / 64-67, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 64 (1 core) and CPUs 64-67 (4 cores), 5 interleaved rounds, end-to-end process wall medians in milliseconds (GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** 93.31 ms (unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 97.85 ms
  - **C -O3:** 101.79 ms
  - **Go:** 159.84 ms
  - **Node V8:** 326.95 ms
  - **Python/NumPy:** 807.65 ms
- **`bn` (200 exact queries on 20-node cascade, Active WIP vs C/Rust/Go):**
  - **Alien -O2:** 7.89 ms
  - **Go:** 5.74 ms
  - **C -O3:** 5.94 ms
  - **Rust -O:** 6.00 ms
  - **Node V8:** 83.95 ms
  - **Python/NumPy:** 158.43 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, Active WIP vs C/Rust/Go):**
  - **Alien -O2:** 28.66 ms
  - **Rust -O:** 15.85 ms
  - **C -O3:** 17.28 ms
  - **Go:** 20.58 ms
  - **Node V8:** 221.98 ms
  - **Python/NumPy:** 806.53 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores, Active WIP vs C/Rust/Go):**
  - **Alien -O2:** 15.82 ms
  - **C -O3:** 8.77 ms
  - **Rust -O:** 8.80 ms
  - **Go:** 11.67 ms
  - **Node V8:** 205.60 ms
  - **Python/NumPy:** 491.33 ms

### Open Compiler Optimization Opportunities

- **HMC Box-Muller and ELF startup (`hmc1`, `hmc4`, `bn`, Active WIP):** Closing the remaining gap on `hmc1`/`hmc4` and `bn` requires reducing compiled ELF initialization work and inlining cross-module `log`/`cos` calls in Box-Muller momentum sampling.
- **Viterbi argmax vectorization (`hmm`, Active WIP):** `row-tree8!` and the linear normalization sweeps now lower to 256-bit AVX2 (`vmulpd`/`vaddpd`), putting `hmm` at `#1` overall (`93.31 ms` vs Rust `97.85 ms` and C `101.79 ms`); adding SIMD `vmaxpd` + argmax mask tracking for `vit-pair!` remains an active compiler opportunity.
