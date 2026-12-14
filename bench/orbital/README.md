# Orbital benchmark

Run from the repository root after building the Alien tools:

```sh
PATH="$PWD/build:$PATH" ./bench/orbital/run.aln /tmp 0 3
```

Choose an available, idle CPU in place of `0`. The runner uses a fresh scratch subdirectory and writes [`results.json`](results.json) only after all six arms and the C sanitizer build agree on the four exact checksums. A fourth argument overrides the output path. The default tools are `clang`, `rustc`, `go`, `node` and `python3` with NumPy. Use `ORBIT_CC`, `ORBIT_SAN_CC`, `ORBIT_RUSTC`, `ORBIT_GO`, `ORBIT_NODE` or `ORBIT_PYTHON` to select actual local executables. The C compiler must have ASan, UBSan and LSan runtimes for the sanitizer run. Little-endian 64-bit hosts are supported.

- **Kepler:** 200,000 signed flights across circular, elliptic, near-parabolic and hyperbolic states; universal variables and safeguarded Halley
- **Lambert:** 20,000 inclined Earth-to-Mars geometry/time pairs; zero-revolution and right-branch one-revolution Izzo solutions
- **Cowell DOP853:** 200 LEO states integrated for ten circular-reference periods in a J2/J3/J4 field; matched embedded tolerances and maximum step
- **Cowell Yoshida-8:** The same 200 states, field and intervals; 2,560 equal macro steps with the same 15-stage eighth-order composition

`emit.py` creates the shared binary64 fixture and translates the scalar comparison kernels in `baseline.py` into C, Rust, Go and JavaScript. Python uses the same kernels over a NumPy-backed contiguous view. Alien calls the real library entry points, including their boundary checks. The DOP853 and Yoshida coefficient tables come directly from `orbit_prop.aln`. The comparison arms use their platform scalar math functions. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. Node warms all four kernels before measuring them. Every arm runs in a fresh process on the same pinned CPU with the same fixture bytes and single-threaded runtime settings. Timings exclude compilation, input loading and checksums. A 32-bit FNV-1a over every signed lane rounded to the nearest `2^-14` checks the numerical output without requiring unrelated scalar math libraries to be bit-identical. The much tighter accuracy bounds and raw transcript parity are verified separately by `./tests/run_pkg_test.aln orbital`.

## Latest Verified Results (`results.json`, CPU 5, 5 Rounds, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

- **4/4 (`100%`) `#1` clean sweep across all six languages:**
  - **Kepler (200,000 flights):** Alien **37.97 ms** (**1.26x** vs Rust `48.00 ms`, **1.45x** vs C `55.03 ms`, **1.79x** vs Go `67.99 ms`, **2.01x** vs Node `76.35 ms`, **33.38x** vs Python/NumPy `1,267.44 ms`).
  - **Lambert (20,000 pairs):** Alien **9.90 ms** (**1.28x** vs Rust `12.64 ms`, **1.34x** vs C `13.22 ms`, **1.44x** vs Go `14.24 ms`, **4.27x** vs Node `42.22 ms`, **28.61x** vs Python/NumPy `283.22 ms`).
  - **Cowell DOP853 (200x10):** Alien **58.38 ms** (**1.17x** vs C `68.46 ms`, **1.51x** vs Rust `88.41 ms`, **2.74x** vs Go `160.21 ms`, **3.23x** vs Node `188.58 ms`, **160.95x** vs Python/NumPy `9,395.95 ms`).
  - **Cowell Yoshida-8 (200x10):** Alien **238.60 ms** (**1.34x** vs C `320.04 ms`, **1.51x** vs Rust `359.68 ms`, **1.80x** vs Node `429.01 ms`, **1.97x** vs Go `468.89 ms`, **56.29x** vs Python/NumPy `13,430.98 ms`).
