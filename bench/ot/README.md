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

- **Open Compiler Optimization Opportunities (`barycenter`):** On `barycenter`, Alien runs pure zero-FFI 512-bit AVX-512 batched outer products and beats C/Rust/Go/Node by 4.60x to 7.32x (`30.27 ms` vs C `139.25 ms`, Rust `143.92 ms`), trailing only Python/NumPy (`27.84 ms`, `+8.7%`) because NumPy dispatches batched matmuls to OpenBLAS AVX-512 DGEMM plus vectorized `log`/`exp`.
- **Structured output:** Pass `--out-json <path>` or set `ALIEN_OUT_JSON=<path>` to emit schema-1 JSON timings, tool versions, sanitizer status, and quantized checksums to `bench/ot/results.json`.

## Latest Verified Results (`results.json`, CPU 96, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

Exact 6-language quantized checksum parity (`2564564596`, `1596936970`, `154613591`), `8.90x` equal-suite geomean vs best native (`3/3 #1` across all native and JS baselines):

- **`sinkhorn` (`#1` overall):** Alien **5.90 ms** (**14.98x** vs Rust `88.38 ms`, **16.60x** C `97.93 ms`, **17.36x** NumPy `102.41 ms`, **29.05x** Go `171.38 ms`, **30.34x** Node `179.03 ms`).
- **`emd` (`#1` overall):** Alien **0.610 ms** (**10.24x** vs Rust `6.247 ms`, **10.93x** C `6.670 ms`, **11.37x** Go `6.937 ms`, **27.37x** Node `16.692 ms`, **245.16x** NumPy `149.533 ms`).
- **`barycenter` (`#1` native):** Alien **30.27 ms** (**4.60x** vs C `139.25 ms`, **4.75x** Rust `143.92 ms`, **6.90x** Node `208.76 ms`, **7.32x** Go `221.49 ms`; trails OpenBLAS-backed NumPy `27.84 ms` by `+8.7%`, `0.92x`).
