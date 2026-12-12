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

## Transparent `-O2` / `-O1` Fallback for `hmc1` and `hmc4`

The runner first attempts to compile `bench/prob/alien_arm.aln` at `-O2`. Because `lib/mcmc_sampler.aln` currently hits a pre-existing `-O2` compiler crash (`LispError: Expected integer` at `xa-air-m4b-pmap-fused`), `bench/prob/run.aln` transparently builds `hmm` and `bn` at `-O2` from `bench/prob/alien_arm_exact.aln` (which imports `hmm` and `bayes_net` without `mcmc_sampler`) and builds `hmc1` and `hmc4` at `-O1` from `bench/prob/alien_arm.aln`. In `bench/prob/results.json`, `hmm` and `bn` are labeled `"Alien -O2"` while `hmc1` and `hmc4` are labeled `"Alien -O1"`, and `alien_opt_tier` records the fallback explicitly.

## Measured Results (CPU 96 / 96-99)

AMD EPYC Genoa host pinned to CPU 96 (1 core) and CPUs 96-99 (4 cores), 5 interleaved rounds, medians in milliseconds (GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5; C ASan+UBSan+LSan clean on all 4 workloads); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols):**
  - **Alien -O2:** 100.64 ms
  - **C -O3:** 99.79 ms
  - **Rust -O:** 95.17 ms
  - **Go:** 156.55 ms
  - **Node V8:** 320.21 ms
  - **Python/NumPy:** 795.06 ms
- **`bn` (200 exact queries on 20-node cascade):**
  - **Alien -O2:** 7.08 ms
  - **C -O3:** 5.08 ms
  - **Rust -O:** 5.15 ms
  - **Go:** 5.25 ms
  - **Node V8:** 78.23 ms
  - **Python/NumPy:** 151.39 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, Alien `-O1` fallback):**
  - **Alien -O1:** 36.95 ms
  - **C -O3:** 16.43 ms
  - **Rust -O:** 15.29 ms
  - **Go:** 19.62 ms
  - **Node V8:** 208.67 ms
  - **Python/NumPy:** 786.66 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores, Alien `-O1` fallback):**
  - **Alien -O1:** 21.27 ms
  - **C -O3:** 8.62 ms
  - **Rust -O:** 8.15 ms
  - **Go:** 10.20 ms
  - **Node V8:** 191.38 ms
  - **Python/NumPy:** 472.29 ms

### Open Compiler Optimization Opportunities

- **Enabling `-O2` on `lib/mcmc_sampler.aln`:** Fixing the pre-existing `xa-air-m4b-pmap-fused` integer crash in `-O2` will let `hmc1` and `hmc4` run at `-O2` instead of `-O1` and remove the need for the `alien_arm_exact.aln` split.
- **HMM log-sum-exp & BN factor elimination:** Reducing loop-overhead and log-domain transcendental dispatch cost in `hmm` and `bayes_net` can close the remaining gap to C and Rust.
