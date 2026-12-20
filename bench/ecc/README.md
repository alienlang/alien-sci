# Error-correcting codes benchmark

Run `PATH="$PWD/build:$PATH" ./bench/ecc/run.aln` from the repository root. The comparison needs a little-endian Linux host, a built Alien toolchain, GCC or Clang, Rust, Go, Node, Python 3.10+ with NumPy, `taskset`, and `uptime`. Set `ALIEN_PYTHON_BIN` to select a Python that has NumPy, `CC` to select the timed C compiler, or `SAN_CC` if a different compiler has the ASan and UBSan runtimes installed. `ECC_BENCH_CPU` overrides the pinned logical CPU. Use `--out-json PATH` to keep a new run separate from the checked-in results.

- **RS:** 1,000 RS(255,223) systematic encodes and 16-error decodes over GF(256), polynomial `0x11d`, starting root 0. Each frame checks the restored information bytes. The syndrome and locator are never replaced by fixture knowledge.
- **LDPC:** 200 normalized/offset min-sum decodes on a regular (3,6) graph with 1,024 variables, 512 checks and 3,072 edges. At most 8 flooding iterations, alpha 0.75 and beta 0.125. The checksum includes all decoded bits, the convergence bit, and iteration counts. The fixture intentionally includes nonconverged frames.
- **Viterbi:** 500 terminated, rate-1/2 K=7 soft trellises with octal generators `(171, 133)` and 256 information bits per frame. Full-width traceback, shifted branch penalties, and per-row score normalization are included.

The five reference languages use the same scalar algorithm from [`kernels.py`](kernels.py). C, Rust, Go and JavaScript source is generated before timing, with no FFI in the measured loops. The Python arm loads fixtures through NumPy and uses contiguous `memoryview` slices for the same scalar loops. The Alien arm invokes the public codec APIs, so input validation and result construction are included; fixed-shape reference loops trust the checked fixtures. I/O, fixture loading, and compilation are excluded. Each arm warms on the same 16-frame prefix twice before sampling, then runs the complete corpus pinned to one logical CPU.

The driver refuses to write [results.json](results.json) unless all six checksums match and the C arm completes all three corpora under ASan, UBSan and leak detection. JSON includes toolchain versions, fixture SHA-256 values, individual samples and their medians, and uptime before and after measurement.

## Latest Results (`results.json`, CPU 134, 7 Repeats, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.062` (max Alien `1.051`), exact 6-language checksum parity (`8551140`, `16469567`, `10507207`), `1.50x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`rs` (`#1` overall):** Alien **36.202 ms** (**2.42x** faster than Go `87.691 ms`, **2.46x** Rust `88.987 ms`, **2.65x** C `96.108 ms`, **4.44x** Node `160.762 ms`, **107.34x** Python `3,885.941 ms`).
- **`viterbi` (`#1` overall):** Alien **16.039 ms** (**1.20x** faster than Rust `19.238 ms`, **1.26x** C `20.221 ms`, **5.55x** Go `88.961 ms`, **8.26x** Node `132.483 ms`, **228.41x** Python `3,663.366 ms`).
- **`ldpc` (`#1` overall):** Alien **5.919 ms** (**1.16x** faster than Rust `6.840 ms`, **2.84x** C `16.803 ms`, **4.78x** Go `28.285 ms`, **5.79x** Node `34.261 ms`, **184.24x** Python `1,090.545 ms`).
