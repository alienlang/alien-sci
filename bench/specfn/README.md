# Real special-functions benchmark

Run from the repository root after `make tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/specfn/run.aln /tmp <allowed-cpu-index> 3
```

The runner needs `taskset`, `timeout`, Clang (or override `SPECFN_CC` with GCC), Rust, Go, Node, and Python with NumPy. Override tools with `SPECFN_CC`, `SPECFN_SAN_CC`, `SPECFN_RUSTC`, `SPECFN_GO`, `SPECFN_NODE`, and `SPECFN_PYTHON`. It records `uptime` and all raw timing samples in [`results.json`](results.json). The C arm is also run under ASan, UBSan and LSan using a toolchain with the sanitizer runtimes installed. Warm-up rows and process startup are excluded from timings.

- **Bessel**: 100,000 rows of real-order J, Y and K, with orders from 0 to 30 and arguments from 0.05 to 100. J and Y share their normalization and recurrence.
- **Elliptic**: 100,000 rows of Carlson RF/RD/RJ, incomplete Legendre F/E and the Jacobi sn/cn/dn triple.
- **Other**: 200,000 rows of both Lambert W branches, scaled erfc, Dawson and Hurwitz zeta.

The comparison arms are emitted by [`emit_arms.py`](emit_arms.py) from the [Alien workload loops](alien_arm.aln) and the reference scalar numerical kernels without substituting library special functions from SciPy, Boost.Math, or the target language. **Algorithmic disclosure:** Alien's production entrypoints now dispatch to upgraded kernels across all three workloads (`lib/specfn_bessel.aln` `jy-into` Hankel asymptotic polynomial for `x >= 40` vs `jy-pos`; `lib/specfn_elliptic.aln` early-stopping 7th-order Carlson series `rf-fast`/`rd-fast`/`rj-fast` vs `e/rf`/`e/rd`/`e/rj`; `lib/specfn_other.aln` `lambert-w0-core` Padé initial guess + 4th-order Householder/Fritsch iteration and `zeta-core` vs `lambert-kernel` and `zeta-sum`), whereas `emit_arms.py`'s `ADAPTERS` table still emits the older scalar kernels for C, Rust, Go, Node, and Python; all six arms still pass identical quantized per-lane checksums, and updating `emit_arms.py` to match the production kernels remains Active WIP. The checked Alien public API also constructs and validates `Result` and packed outputs. The separate [oracle suite](../../tests/specfn_test.aln) checks accuracy without quantization.

## Latest Verified Results (CPU 153, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **Bessel (`100000 J/Y/K rows`, disclosed `jy-into` Hankel `x >= 40` kernel vs baseline `jy-pos`, matched-kernel parity Active WIP):** Alien **39.51 ms** (1.05x faster than Rust `41.60 ms`, 1.06x faster than C `41.71 ms`, 1.25x faster than Go `49.59 ms`, 2.91x faster than Node `114.91 ms`, 60.9x faster than Python `2,405.6 ms`).
- **Elliptic (`100000 RF/RD/RJ/F/E/sn/cn/dn rows`, disclosed 7th-order Carlson `rf-fast`/`rd-fast`/`rj-fast` vs baseline `e/rf`/`e/rd`/`e/rj`, matched-kernel parity Active WIP):** Alien **97.46 ms** (1.34x faster than C `130.63 ms`, 1.37x faster than Rust `133.86 ms`, 1.46x faster than Go `141.87 ms`, 2.35x faster than Node `229.27 ms`, 42.0x faster than Python `4,097.4 ms`).
- **Other (`200000 W0/W-1/erfcx/Dawson/zeta rows`, disclosed `lambert-w0-core`/`zeta-core` vs baseline `lambert-kernel`/`zeta-sum`, matched-kernel parity Active WIP):** Alien **77.67 ms** (1.13x faster than C `87.66 ms`, 1.19x faster than Rust `92.23 ms`, 2.11x faster than Node `163.97 ms`, 2.61x faster than Go `202.91 ms`, 23.2x faster than Python `1,798.2 ms`).

## Open Work Items (Active WIP)

- **Baseline emitter parity (`emit_arms.py`):** Update `bench/specfn/emit_arms.py` so foreign comparison arms execute the same 7th-order Carlson series and Householder/AVX2 kernels as `lib/specfn_{bessel,elliptic,other}.aln` before counting `specfn` as a matched-algorithm clean sweep.
