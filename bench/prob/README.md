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

## Measured Results (CPU 152 / 152-155, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to CPU 152 (1 core) and CPUs 152-155 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all 24 arms `med/min <= 1.110`, max Alien `1.064`; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads; `1.03x` [`1.030x`] `#1` equal-suite geomean vs best native); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **54.18 ms** (**1.81x** faster than Rust, **1.88x** faster than C, **2.95x** faster than Go, **6.06x** Node V8, **14.81x** Python/NumPy; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 98.21 ms
  - **C -O3:** 101.87 ms
  - **Go:** 159.73 ms
  - **Node V8:** 328.51 ms
  - **Python/NumPy:** 802.59 ms
- **`bn` (200 exact queries on 20-node cascade; beats C/Go, `+2.4%` near-tie vs Rust):**
  - **Rust -O:** **5.96 ms**
  - **Alien -O2:** 6.10 ms (beats C `6.12 ms` [`1.00x`], **1.04x** Go `6.33 ms`, **12.04x** Node V8, **24.27x** Python; flat-slab VE in `lib/bayes_net.aln` validating the graph and using min-fill log-space elimination; `+2.4%` near-tie vs Rust on end-to-end process wall time)
  - **C -O3:** 6.12 ms
  - **Go:** 6.33 ms
  - **Node V8:** 73.47 ms
  - **Python/NumPy:** 148.06 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core, `#1` overall):**
  - **Alien -O2:** **15.94 ms** (**1.01x** faster than Rust `16.07 ms`, **1.08x** faster than C `17.17 ms`, **1.29x** faster than Go `20.59 ms`, **13.85x** Node `220.73 ms`, **45.95x** Python `732.58 ms`)
  - **Rust -O:** 16.07 ms
  - **C -O3:** 17.17 ms
  - **Go:** 20.59 ms
  - **Node V8:** 220.73 ms
  - **Python/NumPy:** 732.58 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; Active WIP vs Rust/C/Go):**
  - **Rust -O:** **8.91 ms**
  - **C -O3:** 9.29 ms
  - **Go:** 11.66 ms
  - **Alien -O2:** 14.12 ms (beats Node `199.65 ms` [`14.14x`] and Python `346.06 ms` [`24.51x`]; Active WIP vs Rust/C/Go on end-to-end 4-core process wall time)
  - **Node V8:** 199.65 ms
  - **Python/NumPy:** 346.06 ms

### Open Compiler Optimization Opportunities

- **Process startup & 4-core HMC end-to-end overhead (`hmc4`, Active WIP):** `hmm` leads Rust by `1.81x` (`54.18` vs `98.21 ms`) and GCC 15.2.1 `-O3` by `1.88x` (`101.87 ms`), `hmc1` flips `#1` (`15.94` vs Rust `16.07` / C `17.17 ms`), and `bn` beats C (`6.12 ms`) and Go (`6.33 ms`) within `+2.4%` of Rust (`5.96 ms`), lifting the suite geomean `#1` (`1.03x` vs best native). Closing the remaining end-to-end 4-core process wall gap on `hmc4` (`14.12` vs Rust `8.91` / C `9.29 ms`) requires reducing ELF startup overhead and 4-core worker-pool dispatch cost.
