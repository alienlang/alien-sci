# Error-correcting codes benchmark

Run `PATH="$PWD/build:$PATH" ./bench/ecc/run.aln` from the repository root. The comparison needs a little-endian Linux host, a built Alien toolchain, GCC or Clang, Rust, Go, Node, Python 3.10+ with NumPy, `taskset`, and `uptime`. Set `ALIEN_PYTHON_BIN` to select a Python that has NumPy, `CC` to select the timed C compiler, or `SAN_CC` if a different compiler has the ASan and UBSan runtimes installed. `ECC_BENCH_CPU` overrides the pinned logical CPU. Use `--out-json PATH` to keep a new run separate from the checked-in results.

- **RS:** 1,000 RS(255,223) systematic encodes and 16-error decodes over GF(256), polynomial `0x11d`, starting root 0. Each frame checks the restored information bytes. The syndrome and locator are never replaced by fixture knowledge.
- **LDPC:** 200 normalized/offset min-sum decodes on a regular (3,6) graph with 1,024 variables, 512 checks and 3,072 edges. At most 8 flooding iterations, alpha 0.75 and beta 0.125. The checksum includes all decoded bits, the convergence bit, and iteration counts. The fixture intentionally includes nonconverged frames.
- **Viterbi:** 500 terminated, rate-1/2 K=7 soft trellises with octal generators `(171, 133)` and 256 information bits per frame. Full-width traceback, shifted branch penalties, and per-row score normalization are included.

The five reference languages use the same scalar algorithm from [`kernels.py`](kernels.py). C, Rust, Go and JavaScript source is generated before timing, with no FFI in the measured loops. The Python arm loads fixtures through NumPy and uses contiguous `memoryview` slices for the same scalar loops. The Alien arm invokes the public codec APIs, so input validation and result construction are included; fixed-shape reference loops trust the checked fixtures. I/O, fixture loading, and compilation are excluded. Each arm warms on the same 16-frame prefix twice before sampling, then runs the complete corpus pinned to one logical CPU.

The driver refuses to write [results.json](results.json) unless all six checksums match and the C arm completes all three corpora under ASan, UBSan and leak detection. JSON includes toolchain versions, fixture SHA-256 values, individual samples and their medians, and uptime before and after measurement.

## Latest Results & Open Compiler Optimization Opportunities

- **Pinned CPU 64 medians ([`results.json`](results.json), 5 repeats, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean):**
  - **`rs` (#1 overall):** Alien **35.52 ms** (**2.48x** faster than Go `88.16 ms`, **2.51x** Rust `89.13 ms`, **2.71x** C `96.12 ms`, **4.45x** Node `157.90 ms`, **110x** Python `3,904.41 ms`).
  - **`viterbi` (#1 overall):** Alien **15.82 ms** (**1.22x** faster than Rust `19.27 ms`, **1.30x** C `20.52 ms`, **5.60x** Go `88.63 ms`, **8.66x** Node `137.05 ms`, **233x** Python `3,689.57 ms`).
  - **`ldpc` (Active WIP vs Rust):** Alien **7.11 ms** (**2.31x** faster than C `16.44 ms`, **3.99x** Go `28.37 ms`, **4.84x** Node `34.43 ms`, **153x** Python `1,088.33 ms`; `1.04x` / `4.2%` behind Rust `6.83 ms`).
- **Remaining `ldpc` opportunity (Active WIP):** SIMD QC-LDPC cut `ldpc` by more than 2x vs C; closing the remaining `4.2%` (`0.29 ms`) vs Rust's stack-allocated fixture targets per-frame CSR validation and indirect scatter bounds-check hoisting.
