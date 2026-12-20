# Manifold benchmark

Run `./bench/manifold/run.aln` from the repository root with `build/` on `PATH`. The script pins one CPU, rotates the six arms across three rounds, and warms V8 with one full untimed fit before each sample. Build and interpreter startup are outside the in-process timings. `ALIEN_BENCH_CPU` selects the CPU and `ALIEN_BENCH_ROUNDS` selects the number of rounds. Tool paths can be selected with `ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.

- **`exact`:** 400 x 16 to 2, perplexity 30, 250 updates.
- **`bh`:** 1,200 x 16 to 2, perplexity 30, theta 0.5, 200 updates. The quadtree approximates repulsion; the attraction and the KL history use the full pair set.
- **`metric`:** five-way normalized spectral clustering and 60 metric SMACOF updates on 250 x 16 samples.

All arms construct affinities and fit from identical deterministic input and seeds. The t-SNE checksum concatenates initial, midpoint and final exact KL, rounded to six decimal places. The metric checksum combines a label-permutation-invariant partition hash, final/initial raw stress and final Kruskal Stress-1. `portable.py` defines the independent reference calculations. `emit.py` writes temporary C11, Rust, Go, JavaScript and Python programs; the Python arm batches dense reductions and quadtree visits in NumPy without changing the numerical method. Alien calls the production library, not the reference recipe.

The runner writes [results.json](results.json) only when all six arms agree on each checksum and Clang's address, undefined-behavior and leak sanitizers report no issues in the C arm. The JSON records flags, tool versions, raw timings, medians, and host uptime before and after measurement.

## Latest Verified Results (`results.json`, CPU 154, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.038` (max Alien `1.011`), exact 6-language checksum parity (`2514489:655502:589260`, `3579933:1666226:1431386`, `1211716439:216663:249937`), `2.04x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **Exact t-SNE (`exact`, `#1` overall):** Alien **130.75 ms** (**2.07x** vs C `270.08 ms`, **2.26x** Rust `295.57 ms`, **3.76x** Go `491.14 ms`, **4.31x** Node `563.16 ms`, **15.41x** Python/NumPy `2,015.22 ms`).
- **Barnes-Hut t-SNE (`bh`, `#1` overall):** Alien **1,096.09 ms** (**2.16x** vs C `2,371.59 ms`, **2.33x** Rust `2,549.31 ms`, **3.80x** Go `4,167.09 ms`, **4.54x** Node `4,981.07 ms`, **25.18x** Python/NumPy `27,602.68 ms`).
- **Spectral Clustering + SMACOF (`metric`, `#1` overall):** Alien **19.93 ms** (**1.89x** vs C `37.66 ms`, **3.70x** Go `73.82 ms`, **4.14x** Rust `82.59 ms`, **5.44x** Node `108.36 ms`, **49.53x** Python/NumPy `987.07 ms`).
