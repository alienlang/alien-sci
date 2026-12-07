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
