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

## Measured Results (CPU 6 / 6-9, Full `-O2`)

All four workloads compile cleanly at `-O2` from `bench/prob/alien_arm.aln`. AMD EPYC Genoa host pinned to sibling-clean CPU 6 (1 core) and CPUs 6-9 (4 cores), 7 interleaved rounds, end-to-end process wall medians in milliseconds (all 24 arms `med/min <= 1.130`, max Alien `1.070`; GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5; Clang 21.1.0 C ASan+UBSan+LSan clean on all 4 workloads; `1.004x` `#1` equal-suite geomean vs best native); full raw samples in [`results.json`](results.json).

- **`hmm` (50,000 observations, 32 states, 8 symbols, `#1` overall):**
  - **Alien -O2:** **60.62 ms** (**1.62x** faster than Rust, **1.70x** faster than C, **2.65x** faster than Go, **5.59x** Node V8, **13.33x** Python/NumPy; unit-stride 256-bit AVX2 `row-tree8!`/`scaled-gamma!`/`weigh-norm!`/`weigh-in!`/`scale-in!`/`weigh-sum` + split-group `vit-pair!`, preserving all `> 1e-50` underflow guards)
  - **Rust -O:** 98.44 ms
  - **C -O3:** 102.75 ms
  - **Go:** 160.41 ms
  - **Node V8:** 338.84 ms
  - **Python/NumPy:** 808.16 ms
- **`bn` (200 exact queries on 20-node cascade; beats Go, Active WIP vs C/Rust):**
  - **C -O3:** **6.22 ms**
  - **Rust -O:** 6.33 ms
  - **Alien -O2:** 6.49 ms (**1.04x** Go `6.76 ms`, **13.16x** Node V8, **23.03x** Python; flat-slab VE in `lib/bayes_net.aln` validating the graph and using min-fill log-space elimination; `+2.6%` vs Rust and `+4.4%` vs C on end-to-end process wall time)
  - **Go:** 6.76 ms
  - **Node V8:** 85.42 ms
  - **Python/NumPy:** 149.49 ms
- **`hmc1` (4 chains x 5,000 draws, 1 core; beats C/Go, `+0.2%` near-tie vs Rust):**
  - **Rust -O:** **16.35 ms**
  - **Alien -O2:** 16.38 ms (**1.09x** faster than C `17.87 ms`, **1.30x** faster than Go `21.38 ms`, **14.37x** Node `235.37 ms`, **45.06x** Python `738.16 ms`; `+0.2%` near-tie vs Rust)
  - **C -O3:** 17.87 ms
  - **Go:** 21.38 ms
  - **Node V8:** 235.37 ms
  - **Python/NumPy:** 738.16 ms
- **`hmc4` (4 chains x 5,000 draws, 4 cores; Active WIP vs Rust/C/Go):**
  - **Rust -O:** **9.35 ms**
  - **C -O3:** 9.68 ms
  - **Go:** 11.83 ms
  - **Alien -O2:** 14.28 ms (beats Node `210.24 ms` [`14.72x`] and Python `356.57 ms` [`24.96x`]; Active WIP vs Rust/C/Go on end-to-end 4-core process wall time)
  - **Node V8:** 210.24 ms
  - **Python/NumPy:** 356.57 ms

### Open Compiler Optimization Opportunities

- **Process startup & 4-core HMC / BN end-to-end overhead (`bn`, `hmc4`, Active WIP):** `hmm` leads Rust by `1.62x` (`60.62` vs `98.44 ms`) and GCC 15.2.1 `-O3` by `1.70x` (`102.75 ms`), and `hmc1` beats C by `1.09x` (`16.38` vs `17.87 ms`) while sitting within `+0.2%` of Rust (`16.35 ms`), pushing the suite geomean `#1` (`1.004x` vs best native). Closing the remaining end-to-end process wall gap on `bn` (`6.49` vs C `6.22` / Rust `6.33 ms`) and `hmc4` (`14.28` vs Rust `9.35` / C `9.68 ms`) requires further reducing ELF startup overhead and 4-core worker-pool dispatch cost.
