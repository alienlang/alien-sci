# Probabilistic graphical models benchmark

From the repository root, build the native tools (`make -j4 compiler tools`), then run:

```sh
PATH="$PWD/build:$PATH" ./bench/pgm/run.aln /tmp 0 3
```

Replace `0` with an idle logical CPU allowed by `taskset -pc $$`. Choose a scratch parent you own. The runner requires Clang or GCC, compiler runtime libraries for ASan/UBSan/LSan, Rust, Go, Node, and Python with NumPy. Override tool discovery with `PGM_CC`, `PGM_SAN_CC`, `PGM_RUSTC`, `PGM_GO`, `PGM_NODE`, or `PGM_PYTHON`. Use a real interpreter executable to avoid adding wrapper overhead. The runner rotates the six arms on the same CPU and writes [results.json](results.json) only after every checksum and the sanitized C run pass.

- **HMM:** 10,000 observations, 16 states, eight symbols. Normalized log-space forward/backward, both posterior lattices, and ten categorical Baum-Welch updates. The initial model and every proposal are scored. The checksum includes all eleven likelihoods and the entire fitted model.
- **CRF:** 200 sequences of length 64 with 12 labels. Normalized log-space forward/backward and Viterbi, using the same unary and shared transition fixtures. The checksum includes each log partition, winning score, full path, and one deterministic node and edge probe per sequence.
- **Ising:** A 16×16 open square grid with nonzero fields, 480 bonds, and 25 synchronous variable/factor sweeps with 0.35 probability damping. All node beliefs enter the checksum. Agreement across the arms verifies the iterative computation, not agreement with the exact marginals of a cyclic graph.

All timings include fixture construction, inference, and the quantized digest, and exclude process startup, imports, and the full Node warmup. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `opt-level=3` and `target-cpu=native`, and Go uses `GOAMD64=v3`. Inputs and numeric kernels use binary64 and contiguous buffers or slices, with NumPy using compiled array reductions over the same layouts. Python and NumPy version build suffixes are omitted. Quantization rounds to the nearest `10^-6` (ties away from zero), then applies the 32-bit FNV-1a recurrence to one quantized integer per lane.

## Latest Verified Results (`results.json`, CPU 84, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.062` (max Alien `1.013`), exact 6-language FNV-1a checksum parity (`73945777`, `3113436430`, `2261935693`), `6.06x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **HMM (`#1` overall):** Alien **38.76 ms** (**18.87x** vs C `731.23 ms`, **20.84x** Rust `807.82 ms`, **32.82x** Go `1,271.94 ms`, **39.63x** Node `1,536.04 ms`, **92.22x** Python/NumPy `3,574.09 ms`).
- **CRF (`#1` overall):** Alien **11.06 ms** (**4.17x** vs C `46.14 ms`, **4.79x** Rust `52.98 ms`, **8.01x** Go `88.54 ms`, **9.56x** Node `105.75 ms`, **43.70x** Python/NumPy `483.26 ms`).
- **Ising (`#1` overall):** Alien **1.96 ms** (**2.83x** vs Rust `5.56 ms`, **3.31x** C `6.49 ms`, **7.85x** Go `15.40 ms`, **8.26x** Python/NumPy `16.21 ms`, **14.12x** Node `27.70 ms`).
