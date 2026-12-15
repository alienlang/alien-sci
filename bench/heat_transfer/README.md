# Heat-transfer benchmark

From the repository root, build the native tools and run:

```sh
make -j4 compiler tools
PATH="$PWD/build:$PATH" HEAT_CPU=0 ./bench/heat_transfer/run.aln
```

Use an available, idle logical CPU, ideally with its SMT sibling idle. The harness requires `taskset`, `timeout`, `uptime`, GCC, Clang with compiler-rt, Rust, Go, Node, and Python with NumPy. Set `HEAT_CC`, `HEAT_CLANG`, `HEAT_RUSTC`, `HEAT_GO`, `HEAT_NODE`, or `HEAT_PYTHON` to absolute executable paths if needed. Set `HEAT_ROUNDS` to change the default five interleaved samples or `HEAT_RESULTS` to choose a different output file.

- **ADI:** 64 × 64 interior nodes, 200 Peaceman-Rachford steps. The same Thomas factors and directional transpose are used in each arm.
- **Radiosity:** 100 mixed temperature/power prescriptions on a 32-surface enclosure. Each case assembles and eliminates the same dense, diagonally dominant system; no arm reuses the factorization across cases.
- **Rating:** 20,000 points across six effectiveness-NTU arrangements, including zero and unity capacity ratios. Each sample also inverts NTU and evaluates a blackbody fraction using the same two Planck series branches.

The benchmark excludes process startup and warmup. Node runs 550 kernel calls before a full untimed run of each workload. The NumPy arm batches independent equations without changing the discretization or elimination algorithm. The Alien arm calls the checked public APIs; other arms use the same known-valid fixtures directly. Every numerical output lane is quantized to six fractional digits and folded into a fixed-width checksum. All six arms and the Clang C11 ASan/UBSan/LSan runs must reproduce the same three checksums before the harness writes [results.json](results.json). The results contain raw samples, medians, selected flags, and `uptime` before and after measurement.

## Latest Verified Results (CPU 104, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean, All Arms `med/min <= 1.066`)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages ([`results.json`](results.json)):

- **ADI (`adi`):** Alien `-O2` **3.83 ms** (**1.50x** faster than C `5.73 ms`, **1.88x** Go `7.19 ms`, **2.00x** Rust `7.67 ms`, **2.16x** Node `8.28 ms`, **31.71x** Python/NumPy `121.33 ms`).
- **Radiosity (`radiosity`):** Alien `-O2` **0.447 ms** (**1.13x** faster than C `0.505 ms`, **1.52x** Rust `0.681 ms`, **2.61x** Go `1.167 ms`, **4.95x** Node `2.214 ms`, **76.88x** Python/NumPy `34.374 ms`).
- **Rating (`rating`):** Alien `-O2` **9.22 ms** (**2.14x** faster than Rust `19.73 ms`, **2.26x** C `20.80 ms`, **2.51x** Go `23.19 ms`, **2.56x** Node `23.59 ms`, **73.76x** Python/NumPy `680.27 ms`).
