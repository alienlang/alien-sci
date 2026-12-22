# Quantitative-finance benchmark (`num.sobol`, `num.pde_fd`, `quant`)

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

AMD EPYC Genoa host pinned to CPU `144` (1 core) and CPUs `144-151` (8 cores); `--reps 5 --slow-reps 1`; GCC 15.2.1, Go 1.27.3, Node.js 24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan CLEAN (all 24 arms `med/min <= 1.042`, max 1c Alien `1.007`). Kernel milliseconds, median of 5 samples (Python: 1 sample); full raw samples in [`results.json`](results.json). All 8 arms printed identical IEEE-754 bit checksums on all three workloads.

- **Alien -O2, 1 core (3/3 `#1` clean sweep):**
  - **Asian 524,288 x 12 (ms):** **219.5** (**1.79x** C, **2.23x** Go)
  - **PSOR 200 x 2,000 (ms):** **21.4** (**1.29x** Go, **1.58x** C)
  - **100,000 IV (ms):** **50.1** (**1.08x** C, **1.38x** Go)
- **Alien -O2, 8 cores (3/3 `#1` clean sweep):**
  - **Asian 524,288 x 12 (ms):** **43.9** (**1.48x** C, **1.84x** Go)
  - **PSOR 200 x 2,000 (ms):** **21.3** (**1.26x** Go, **1.58x** C)
  - **100,000 IV (ms):** **9.2** (**1.02x** C, **1.37x** Go)
- **C -O3 -march=native, 1 core:**
  - **Asian 524,288 x 12 (ms):** 393.9
  - **PSOR 200 x 2,000 (ms):** 33.8
  - **100,000 IV (ms):** 54.2
- **C -O3 -march=native, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 65.1
  - **PSOR 200 x 2,000 (ms):** 33.7
  - **100,000 IV (ms):** 9.4
- **Go, 1 core:**
  - **Asian 524,288 x 12 (ms):** 489.7
  - **PSOR 200 x 2,000 (ms):** 27.6
  - **100,000 IV (ms):** 69.1
- **Go, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 80.9
  - **PSOR 200 x 2,000 (ms):** 26.9
  - **100,000 IV (ms):** 12.7
- **Node.js, 1 core:**
  - **Asian 524,288 x 12 (ms):** 918.7
  - **PSOR 200 x 2,000 (ms):** 54.1
  - **100,000 IV (ms):** 208.6
- **Python, 1 core:**
  - **Asian 524,288 x 12 (ms):** 14,087.5
  - **PSOR 200 x 2,000 (ms):** 554.5
  - **100,000 IV (ms):** 2,040.8

Checksums: Asian `401614f602ec417d` (5.520469709081564), PSOR `401aa38896cefa67` (6.659700733550017), IV sum `40e116f7630f6962` (34999.730842309786). Alien sweeps **3/3 `#1`** across both 1-core and 8-core arms on Asian QMC, Crank-Nicolson PSOR, and 100,000 implied-volatility inversions while preserving bit-identical IEEE-754 checksums.
