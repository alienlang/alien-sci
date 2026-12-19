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

## Latest Verified Results (`results.json`, CPU 13, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

- **4/4 (`100%`) `#1` clean sweep across all six languages (all 24 arms `med/min <= 1.030`, max Alien `1.007`, `1.93x` equal-suite geomean vs best native):**
  - **Kepler (200,000 flights):** Alien **21.19 ms** (**2.21x** vs Rust `46.85 ms`, **2.58x** vs C `54.58 ms`, **3.06x** vs Go `64.92 ms`, **3.46x** vs Node `73.40 ms`, **56.48x** vs Python/NumPy `1,196.82 ms`).
  - **Lambert (20,000 pairs):** Alien **5.30 ms** (**2.36x** vs Rust `12.52 ms`, **2.42x** vs C `12.84 ms`, **2.62x** vs Go `13.90 ms`, **7.08x** vs Node `37.55 ms`, **51.50x** vs Python/NumPy `272.97 ms`).
  - **Cowell DOP853 (200x10):** Alien **43.29 ms** (**1.48x** vs C `64.14 ms`, **1.95x** vs Rust `84.27 ms`, **3.38x** vs Go `146.33 ms`, **3.90x** vs Node `169.02 ms`, **202.83x** vs Python/NumPy `8,780.63 ms`).
  - **Cowell Yoshida-8 (200x10):** Alien **179.69 ms** (**1.77x** vs C `318.84 ms`, **1.99x** vs Rust `357.35 ms`, **2.34x** vs Node `420.36 ms`, **2.57x** vs Go `461.68 ms`, **69.69x** vs Python/NumPy `12,522.53 ms`).
