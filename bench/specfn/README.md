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

- **Bessel (`100000 J/Y/K rows`, Active WIP vs C/Rust):** Alien **47.02 ms** (down from `51.05 ms`; beats Go `49.23 ms`, Node `113.50 ms`, Python `2,255 ms`; within `1.13x` of matched Rust `41.44 ms` and C `41.54 ms`) with all six arms running the identical single-pass fused `hankel-pq` and 65-entry `INV_K` table algorithm.
- **Elliptic (`100000 RF/RD/RJ/F/E/sn/cn/dn rows`, Active WIP vs C/Rust/Go):** Alien **146.90 ms** (beats Node `226.48 ms`, Python `4,151 ms`; vs C `128.85 ms`, Rust `131.33 ms`, Go `140.23 ms`).
- **Other (`200000 W0/W-1/erfcx/Dawson/zeta rows`, Active WIP vs C/Rust):** Alien **116.09 ms** (beats Node `161.86 ms`, Go `201.56 ms`, Python `1,869 ms`; vs C `87.16 ms`, Rust `91.89 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Pure-Lisp `sin`/`cos`/`pow`/`log`/`exp` and hardware FMA3 (`bessel`, `elliptic`, `other`):** On 100% matched kernels, `bessel`'s ~5.5 ms gap to C/Rust and `other`'s gap come primarily from pure-Lisp `ml.math_pure/{sin,cos,pow-k,log-k,exp-k}` vs glibc libm and missing hardware FMA3 contraction (`elliptic` also pays per-step `f64sqrt` + `divsd` latency). Direct AVX2/FMA3 lowering and unboxed multi-value `f64` returns are Active WIP.
