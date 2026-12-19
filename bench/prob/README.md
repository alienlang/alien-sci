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

## Measured Results (CPU 38 / 38-41, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to sibling-clean CPU 38 (1 core) and CPUs 38-41 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all compiled and Python arms `med/min <= 1.150`, Node `bn` `1.213` disclosed; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads; `1.01x` `#1` equal-suite geomean vs best native); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **59.44 ms** (**1.65x** faster than Rust, **1.71x** faster than C, **2.69x** faster than Go, **5.48x** Node V8, **13.59x** Python/NumPy; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 97.95 ms
  - **C -O3:** 101.71 ms
  - **Go:** 159.90 ms
  - **Node V8:** 325.44 ms
  - **Python/NumPy:** 807.59 ms
- **`bn` (200 exact queries on 20-node cascade; beats Rust/Go, `+2.0%` near-tie vs C):**
  - **C -O3:** **6.20 ms**
  - **Alien -O2:** 6.32 ms (beats Rust `6.34 ms`, **1.06x** Go `6.70 ms`, **13.53x** Node V8, **23.41x** Python; flat-slab VE in `lib/bayes_net.aln` validating the graph and using min-fill log-space elimination; `+2.0%` near-tie vs C on end-to-end process wall time)
  - **Rust -O:** 6.34 ms
  - **Go:** 6.70 ms
  - **Node V8:** 85.48 ms
  - **Python/NumPy:** 147.97 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core; beats C/Go, `+0.4%` near-tie vs Rust):**
  - **Rust -O:** **15.86 ms**
  - **Alien -O2:** 15.92 ms (**1.09x** faster than C `17.37 ms`, **1.28x** faster than Go `20.42 ms`, **14.23x** Node `226.62 ms`, **46.47x** Python `739.81 ms`; `+0.4%` near-tie vs Rust)
  - **C -O3:** 17.37 ms
  - **Go:** 20.42 ms
  - **Node V8:** 226.62 ms
  - **Python/NumPy:** 739.81 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; Active WIP vs Rust/C/Go):**
  - **Rust -O:** **9.35 ms**
  - **C -O3:** 9.48 ms
  - **Go:** 11.72 ms
  - **Alien -O2:** 14.44 ms (beats Node `205.02 ms` [`14.20x`] and Python `365.78 ms` [`25.33x`]; Active WIP vs Rust/C/Go on end-to-end 4-core process wall time)
  - **Node V8:** 205.02 ms
  - **Python/NumPy:** 365.78 ms

### Open Compiler Optimization Opportunities

- **Process startup & 4-core HMC end-to-end overhead (`hmc4`, Active WIP):** `hmm` leads Rust by `1.65x` (`59.44` vs `97.95 ms`) and GCC 15.2.1 `-O3` by `1.71x` (`101.71 ms`), `bn` beats Rust (`6.34 ms`) and Go (`6.70 ms`) within `+2.0%` of C (`6.20 ms`), and `hmc1` beats C by `1.09x` (`15.92` vs `17.37 ms`) within `+0.4%` of Rust (`15.86 ms`), pushing the suite geomean `#1` (`1.01x` vs best native). Closing the remaining end-to-end 4-core process wall gap on `hmc4` (`14.44` vs Rust `9.35` / C `9.48 ms`) requires reducing ELF startup overhead and 4-core worker-pool dispatch cost.
