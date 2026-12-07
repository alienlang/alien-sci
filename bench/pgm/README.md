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
