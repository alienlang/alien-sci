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

## Open Compiler Optimization Opportunities

- **Pinned CPU 0 medians ([`results.json`](results.json), 5 rounds, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS):** Alien ranks #1 overall on Cowell DOP853 (`61.00 ms` vs C `69.87 ms`, Rust `93.68 ms`) and Cowell Yoshida-8 (`239.77 ms` vs C `322.20 ms`, Rust `360.62 ms`), and beats Go, Node, and Python on Kepler while preserving the exact unquantized `orbital_test` SHA-256 digest (`736b8dc7352d26075453afce3ef4ffc4240cb3257f8a8cf90d665fbbd837e192`).
- **Kepler (`66.46 ms` vs Rust `49.16 ms`, C `55.41 ms`, Active WIP):** Eliminated duplicate `udiff/sk` division in `with-univ-hyp-fast` with 0-ULP identity (`0.5 * udk`). `perf annotate` shows `batch-loop` (25.7%) spills ~22 XMM registers (`-0x58..-0x160(%rbp)`) across inlined `kepler-step-m` and `anomaly-el!`/`anomaly-hyp-std!` (26.1%). Tighter XMM register allocation across multi-branch Halley loops and FMA contraction options (when unquantized bit-pinning is not required) remain active compiler opportunities.
- **Lambert (`16.39 ms` vs Rust `12.84 ms`, C `13.57 ms`, Active WIP):** Lower register spill pressure in `orbit_lambert/minimum-x` and `solve-multi`/`solve-zero` plus vectorization of independent geometry lanes would narrow the remaining gap while keeping the golden digest intact.
