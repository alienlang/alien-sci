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

## Results (2026-12-06)

192-vCPU AMD EPYC Genoa host, shared with other jobs (load average 158 to 179 during the run, so absolute times are noisy); `--reps 5 --slow-reps 1`; GCC 11.5, Go 1.27, Node.js 24, Python 3.12. Kernel milliseconds, median of 5 samples (Python: 1 sample). All 8 arms printed identical checksums on all three workloads, and the C sanitizer build ran clean.

- **Alien -O2, 1 core:**
  - **Asian 524,288 x 12 (ms):** 928.1
  - **PSOR 200 x 2,000 (ms):** 42.9
  - **100,000 IV (ms):** 142.1
- **Alien -O2, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 212.8
  - **PSOR 200 x 2,000 (ms):** 60.3
  - **100,000 IV (ms):** 41.8
- **C -O3, 1 core:**
  - **Asian 524,288 x 12 (ms):** 399.0
  - **PSOR 200 x 2,000 (ms):** 31.9
  - **100,000 IV (ms):** 56.0
- **C -O3, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 105.5
  - **PSOR 200 x 2,000 (ms):** 32.2
  - **100,000 IV (ms):** 16.9
- **Go, 1 core:**
  - **Asian 524,288 x 12 (ms):** 438.3
  - **PSOR 200 x 2,000 (ms):** 25.5
  - **100,000 IV (ms):** 63.0
- **Go, 8 cores:**
  - **Asian 524,288 x 12 (ms):** 109.0
  - **PSOR 200 x 2,000 (ms):** 25.8
  - **100,000 IV (ms):** 19.6
- **Node.js, 1 core:**
  - **Asian 524,288 x 12 (ms):** 821.7
  - **PSOR 200 x 2,000 (ms):** 63.3
  - **100,000 IV (ms):** 215.5
- **Python, 1 core:**
  - **Asian 524,288 x 12 (ms):** 12814.5
  - **PSOR 200 x 2,000 (ms):** 456.2
  - **100,000 IV (ms):** 1777.2

Checksums: Asian `401614f602ec417d` (5.520469709081564), PSOR `401aa38896cefa67` (6.659700733550017), IV sum `40e116f7630f6962` (34999.730842309786). The PSOR workload is single-threaded, so its 8-core rows only show scheduling noise.

Alien beats Node.js on PSOR and implied volatility and Python everywhere, and trails C and Go by 1.3x to 2.5x. The gap is in scalar floating-point code generation rather than in the algorithms: the shared fdlibm `exp` runs about 3x slower than the same C code (with bit-identical results), f64 arguments and results that cross a module boundary or an `if` join are boxed, and each f64 constant is loaded through two memory operations. Closing it needs general compiler work, not library changes.
