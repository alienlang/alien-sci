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

## Latest Verified Results (CPU 16, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean, All 18 Arms `med/min <= 1.069`)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (`1.95x` equal-suite geomean vs best native; [`results.json`](results.json)):

- **ADI (`adi`):** Alien `-O2` **3.23 ms** (**1.79x** faster than C `5.78 ms`, **2.24x** Go `7.24 ms`, **2.39x** Rust `7.72 ms`, **2.59x** Node `8.37 ms`, **37.33x** Python/NumPy `120.44 ms`).
- **Radiosity (`radiosity`):** Alien `-O2` **0.324 ms** (**1.61x** faster than C `0.521 ms`, **2.02x** Rust `0.654 ms`, **3.64x** Go `1.177 ms`, **6.87x** Node `2.223 ms`, **105.70x** Python/NumPy `34.199 ms`).
- **Rating (`rating`):** Alien `-O2` **7.72 ms** (**2.57x** faster than Rust `19.82 ms`, **2.71x** C `20.92 ms`, **3.03x** Go `23.36 ms`, **3.10x** Node `23.92 ms`, **87.46x** Python/NumPy `675.46 ms`).
