# Real special-functions benchmark

Run from the repository root after `make tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/specfn/run.aln /tmp <allowed-cpu-index> 3
```

The runner needs `taskset`, `timeout`, Clang (or override `SPECFN_CC` with GCC), Rust, Go, Node, and Python with NumPy. Override tools with `SPECFN_CC`, `SPECFN_SAN_CC`, `SPECFN_RUSTC`, `SPECFN_GO`, `SPECFN_NODE`, and `SPECFN_PYTHON`. It records `uptime` and all raw timing samples in [`results.json`](results.json). The C arm is also run under ASan, UBSan and LSan using a toolchain with the sanitizer runtimes installed. Warm-up rows and process startup are excluded from timings.

- **Bessel**: 100,000 rows of real-order J, Y and K, with orders from 0 to 30 and arguments from 0.05 to 100. J and Y share their normalization and recurrence.
- **Elliptic**: 100,000 rows of Carlson RF/RD/RJ, incomplete Legendre F/E and the Jacobi sn/cn/dn triple.
- **Other**: 200,000 rows of both Lambert W branches, scaled erfc, Dawson and Hurwitz zeta.

The comparison arms are emitted from the same [Alien workload loops](alien_arm.aln) and the production numerical kernels. They do not substitute library special functions from SciPy, Boost.Math or the target language. They use native elementary math, binary64 arithmetic and the same per-lane quantization. The checked Alien public API also constructs and validates `Result` and packed outputs. The Python arm uses NumPy for fixed-width batch descriptors and executes the same scalar, branch-dependent kernels in Python. The checksums verify every computed lane after quantization; the separate [oracle suite](../../tests/specfn_test.aln) checks accuracy without quantization.

## Latest Verified Results (CPU 64, Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **Bessel (`100000 J/Y/K rows`):** Alien **46.82 ms** (`#1` overall; beats C `48.89 ms`, Rust `51.37 ms`, Go `58.37 ms`, Node `116.35 ms`, Python `2,638 ms`) via zero-alloc `specfn-jy-into`/`specfn-kv-f64`, table-driven `1/k` Hankel/K asymptotic series, single-`1/dn` complex CF2, and incremental CF1.
- **Elliptic (`100000 RF/RD/RJ/F/E/sn/cn/dn rows`):** Alien **146.80 ms** (beats Node `226.65 ms`, Python `4,154 ms`; vs C `129.28 ms`, Rust `131.61 ms`, Go `140.44 ms`).
- **Other (`200000 W0/W-1/erfcx/Dawson/zeta rows`):** Alien **117.61 ms** (beats Node `160.65 ms`, Go `201.91 ms`, Python `1,875 ms`; vs C `87.13 ms`, Rust `91.84 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Pure-Lisp `pow`/`log`/`exp` and multi-return unboxing (`elliptic`, `other`):** `specfn_other` spends the majority of its gap to C/Rust inside `ml.math_pure/{pow-k,log-k,exp-k}` vs glibc libm, while `specfn_elliptic` pays per-step `f64sqrt` + `divsd` latency without hardware FMA3 contraction. Direct AVX2/FMA3 lowering and unboxed multi-value `f64` returns are Active WIP.
