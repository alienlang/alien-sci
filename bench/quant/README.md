# Quantitative-finance benchmark (`sobol`, `pde_fd`, `quant`)

[`run.aln`](run.aln) times three workloads on the pure Alien libraries and on line-by-line ports in C, Go, Node.js and Python. Every arm uses the same algorithms and the same floating-point operation order: fdlibm `exp`/`log`/`erfc`, Acklam plus one Halley step for the inverse normal, Joe-Kuo Sobol directions with Gray-code stepping, the Brownian bridge, Crank-Nicolson PSOR, and Halley/Brent implied volatility. Work is split into the same 64 slices on every arm and folded in slice order, so all arms must print the same IEEE-754 bits. A checksum mismatch fails the run.

- **`asian`:** 524,288-path, 12-date arithmetic-average Asian call (S = K = 100, T = 1, r = 5%, q = 2%, sigma = 20%) by centred Sobol QMC with a Brownian bridge
- **`psor`:** American put on a 200 x 2,000 Crank-Nicolson grid solved by projected SOR with Rannacher start-up (single-threaded)
- **`iv`:** 100,000 implied-volatility inversions over calls and puts with K/S in [e^-0.4, e^0.4], T in [0.25, 2] and sigma in [0.1, 0.6]

Arms: Alien `-O2` (1 core, and 8 cores through `pmap-vec`), C `-O3 -march=native -ffp-contract=off` (1 and 8 threads), Go (1 and 8 goroutines, `GOAMD64=v1` so nothing is fused), Node.js and Python (1 core). The C arm is first built with `-fsanitize=address,undefined` and run on every workload with leak detection. Each arm times its kernel in process (`ms=`) and reports its peak RSS from `VmHWM`; 1-core samples are pinned to one CPU and 8-core samples to eight with `taskset`, rounds rotate the arm order, and the load average is printed around each workload.

```sh
PATH="$PWD/build:$PATH" ./bench/quant/run.aln [--reps N] [--slow-reps N] [--cpu K] [--only asian|psor|iv]
```

`ALIEN_PYTHON_BIN`, `ALIEN_NODE_BIN` and `ALIEN_SANITIZER_CC` select the Python interpreter, the Node.js binary and a compiler that links the sanitizers. Missing toolchains print `[SKIP]`.

## Results

AMD EPYC Genoa host pinned to CPU 0 (1 core) and CPUs 0-7 (8 cores); `--reps 5 --slow-reps 1`; GCC 15.2.1, Go 1.27.3, Node.js 24.19.0, Python 3.14.10, Clang 21.1.0 C ASan+UBSan+LSan clean. Kernel milliseconds, median of 5 samples (Python: 1 sample); full raw samples in [`results.json`](results.json). All 8 arms printed identical IEEE-754 bit checksums on all three workloads.

- **Alien -O2, 1 core (#1 on Asian QMC and PSOR):**
  - **Asian 524,288 x 12 (ms):** 409.0
  - **PSOR 200 x 2,000 (ms):** 22.2
  - **100,000 IV (ms):** 68.7
- **Alien -O2, 8 cores (#1 on Asian QMC and PSOR):**
  - **Asian 524,288 x 12 (ms):** 75.6
  - **PSOR 200 x 2,000 (ms):** 21.4
  - **100,000 IV (ms):** 12.6
- **C -O3 -march=native, 1 core:**
  - **Asian 524,288 x 12 (ms):** 415.2
  - **PSOR 200 x 2,000 (ms):** 34.4
  - **100,000 IV (ms):** 55.9
- **C -O3 -march=native, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 97.3
  - **PSOR 200 x 2,000 (ms):** 33.6
  - **100,000 IV (ms):** 9.3
- **Go, 1 core:**
  - **Asian 524,288 x 12 (ms):** 520.8
  - **PSOR 200 x 2,000 (ms):** 28.5
  - **100,000 IV (ms):** 73.8
- **Go, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 113.3
  - **PSOR 200 x 2,000 (ms):** 26.8
  - **100,000 IV (ms):** 12.6
- **Node.js, 1 core:**
  - **Asian 524,288 x 12 (ms):** 1045.6
  - **PSOR 200 x 2,000 (ms):** 61.6
  - **100,000 IV (ms):** 243.4
- **Python, 1 core:**
  - **Asian 524,288 x 12 (ms):** 18822.9
  - **PSOR 200 x 2,000 (ms):** 686.1
  - **100,000 IV (ms):** 2633.0

Checksums: Asian `401614f602ec417d` (5.520469709081564), PSOR `401aa38896cefa67` (6.659700733550017), IV sum `40e116f7630f6962` (34999.730842309786). Alien ranks #1 on Asian QMC (1c 409.0 vs C 415.2 ms; 8c 75.6 vs C 97.3 ms) and Crank-Nicolson PSOR (1c 22.2 vs Go 28.5 / C 34.4 ms; 8c 21.4 vs Go 26.8 / C 33.6 ms), and beats Go, Node.js, and Python on 1c IV while tying Go at 8c IV and trailing GCC 15.2.1 on 1c and 8c IV. Eliminating redundant `reprices-fused?` passes via tight residual+step convergence bounds (`check-iv-signed`) trimmed IV while preserving identical IEEE-754 bit checksums.

### Open Compiler Optimization Opportunities

- **1-core and 8-core IV (`68.7 ms` 1c vs C `55.9 ms`; `12.6 ms` 8c vs C `9.3 ms`, Active WIP):** `perf annotate` on `quant_bs/halley-raw` (44.6% of runtime) shows ~6 KB of inline near-range `black-near-t` + `norm-pdf-near-t` code spilling XMM temporaries (`-0x50..-0x100(%rbp)`) across the 8-XMM Halley loop. Tighter XMM live-range splitting and FMA-contracted scalar math options (for non-bit-pinned callers) remain active compiler opportunities.
