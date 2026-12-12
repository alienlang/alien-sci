# Optimal transport benchmark

From the checkout root, build the Alien tools, then run:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/ot/run.aln
```

Choose an idle allowed CPU (`taskset -pc $$`). The runner records `uptime` before and after. It rotates language order each round, then reports the median of five process samples. Each process builds the same fixture, warms up with one solve, then reports its fastest of three timed solves. Timed regions include solver setup, allocations and result checks; they exclude fixture construction, process startup and the output checksum. All solves run on one allowed CPU, including Python/NumPy's BLAS. `ALIEN_BENCH_ROUNDS` overrides the number of rounds. `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_SANITIZER_CC` select host tools. Missing optional tools are reported as skips.

- **Sinkhorn:** 256 by 256 displacement-plus-noise cost, unit uniform histograms, epsilon 0.05, exactly 100 row/column log-sum-exp sweeps.
- **EMD:** 96 by 96 permutation-centered costs with distinct nonuniform masses. Northwest basis, unit-scale costs, reduced-cost pricing, Bland fallback on degenerate steps, and a final LP certificate.
- **Barycenter:** Four equal-weight normalized Gaussians on a 64 by 64 grid, full separable Gaussian stencil with epsilon 48 in squared grid units, exactly 40 Solomon sweeps.

Alien uses `-O2`; C uses `-O3 -march=native -ffp-contract=off`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go and Node use their normal release/JIT settings. NumPy uses whole-array reductions for the same updates and batched matrix products for the same separable convolution. Scalar arms use ordered reductions with their native math implementation. The runner rejects any changed quantized FNV-1a checksum over all plan or density lanes and, where applicable, the transport cost. It separately runs all three C workloads under ASan, UBSan and LSan, when available.

- **Open Compiler Optimization Opportunities (`barycenter`, `sinkhorn`):** On `barycenter`, Alien runs pure zero-FFI 256-bit AVX2+FMA3 batched outer products and beats C/Rust/Go/Node by 4.7x to 7.3x, trailing only Python/NumPy by ~2.8% because NumPy dispatches batched matmuls to OpenBLAS 512-bit AVX-512 DGEMM plus vectorized `log`/`exp`. On `sinkhorn`, Alien beats C/NumPy/Go/Node and sits within ~4% of Rust `-O3`, bounded by scalar `exp`/`log` throughput in the inner log-sum-exp sweep.
- **Structured output:** Pass `--out-json <path>` or set `ALIEN_OUT_JSON=<path>` to emit schema-1 JSON timings, tool versions, sanitizer status, and quantized checksums to `bench/ot/results.json`.
