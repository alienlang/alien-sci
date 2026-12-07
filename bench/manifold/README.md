# Manifold benchmark

Run `./bench/manifold/run.aln` from the repository root with `build/` on `PATH`. The script pins one CPU, rotates the six arms across three rounds, and warms V8 with one full untimed fit before each sample. Build and interpreter startup are outside the in-process timings. `ALIEN_BENCH_CPU` selects the CPU and `ALIEN_BENCH_ROUNDS` selects the number of rounds. Tool paths can be selected with `ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.

- **`exact`:** 400 x 16 to 2, perplexity 30, 250 updates.
- **`bh`:** 1,200 x 16 to 2, perplexity 30, theta 0.5, 200 updates. The quadtree approximates repulsion; the attraction and the KL history use the full pair set.
- **`metric`:** five-way normalized spectral clustering and 60 metric SMACOF updates on 250 x 16 samples.

All arms construct affinities and fit from identical deterministic input and seeds. The t-SNE checksum concatenates initial, midpoint and final exact KL, rounded to six decimal places. The metric checksum combines a label-permutation-invariant partition hash, final/initial raw stress and final Kruskal Stress-1. `portable.py` defines the independent reference calculations. `emit.py` writes temporary C11, Rust, Go, JavaScript and Python programs; the Python arm batches dense reductions and quadtree visits in NumPy without changing the numerical method. Alien calls the production library, not the reference recipe.

The runner writes [results.json](results.json) only when all six arms agree on each checksum and Clang's address, undefined-behavior and leak sanitizers report no issues in the C arm. The JSON records flags, tool versions, raw timings, medians, and host uptime before and after measurement.
