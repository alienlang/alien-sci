# Stiff ODE and index-1 DAE benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=0 ./bench/stiff_ode/run.aln --out-json bench/stiff_ode/results.json
```

Choose a quiet allowed logical CPU with `ALIEN_BENCH_CPU`. The runner rotates arm order for three timed rounds by default (`ALIEN_BENCH_ROUNDS` overrides it), records uptime before and after, and reports the median in-process solve time. It excludes build, process startup, checksum computation, solver input construction, and four Node warmup solves. Set `ALIEN_PYTHON_BIN` to Python 3.9+ with NumPy and `ALIEN_NODE_BIN` to Node when the default interpreters are wrappers. `ALIEN_CC` defaults to Clang; `ALIEN_SANITIZER_CC` and `ALIEN_GCC` can locate a C compiler with ASan, UBSan, and LSan runtimes. The script fails closed on a missing arm, checksum mismatch, or sanitizer diagnostic.

- **`vdp`:** Radau IIA 5, Van der Pol with µ=1000, `(2,0)`, `[0,3000]`, exact Jacobian
- **`robertson`:** Radau IIA 5, Robertson kinetics, `(1,0,0)`, `[0,1e7]`, finite-difference Jacobian
- **`brusselator`:** BDF 1–5, 128 two-species sites, `[0,20]`, two diagonals on each side, colored finite differences and compact pivoted band LU
- **`akzo50`:** Radau IIA 5, Akzo-Nobel with five differential and one algebraic equation, `[0,180]`, repeated 50 times from the same consistent state

The Brusselator uses `A=1`, `B=3`, `D=0.02`, grid spacing `1/129`, and fixed endpoint concentrations `(1,3)`. Interior `u_i=1+1e-5(i+1)(128-i)` for `i=0..127`; `v_i=3`. Radau uses `rtol=1e-8`, `atol=1e-10`; BDF uses `2e-10` and `2e-12`. Finite differences scale the perturbation by the state magnitude and `atol`; the Akzo algebraic tolerance is mapped from state units through its Jacobian row. Radau uses the real/complex diagonalization, embedded estimator, and Gustafsson controller in every arm; BDF uses the same backward differences, order controller and pivot-fill rules. No SciPy or BLAS solve is timed. The C, Rust, Go and JavaScript kernels are generated into a temporary directory from the typed numerical code in [`baseline.py`](baseline.py) by [`emit_port.py`](emit_port.py), not wrappers around one compiled engine. The Python arm runs that code with NumPy storage; the Alien arm calls the library implementations. The ports specialize to the fixed workloads, while the Alien library also validates inputs and callbacks.

C uses `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`. Every arm runs pinned to the same single logical CPU. The endpoint fingerprint is FNV-1a over all components, each rounded to a signed `1e-5` absolute unit and encoded as a 32-bit little-endian word. The runner verifies that all six checksums match and that each arm's accepted-step count is repeatable. An untimed C run with all three sanitizers must match the same checksum. Raw timings, accepted-step counts, fingerprint and sanitizer status are in [`results.json`](results.json).

## Latest Verified Results (4/4 `#1` Clean Sweep; CPU 50, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All compiled & Python arms `med/min <= 1.053` (`1.82x` equal-suite geomean vs best native; Node `robertson` JIT jitter disclosed below):

- **`vdp` (Radau IIA 5, `#1` overall):** Alien **2.20 ms** (**1.91x** faster than C `4.21 ms`, **2.04x** Go `4.48 ms`, **2.07x** Rust `4.56 ms`, **2.84x** Node `6.24 ms`, **290.39x** Python `638.62 ms`).
- **`robertson` (Radau IIA 5, `#1` overall):** Alien **0.64 ms** (**1.50x** faster than C `0.97 ms`, **1.68x** Rust `1.08 ms`, **1.96x** Go `1.26 ms`, **10.64x** Node `6.86 ms` [high JIT jitter: `min 1.60 ms`, `med/min 4.286`], **275.80x** Python `177.67 ms`).
- **`brusselator` (BDF 1-5, `#1` overall):** Alien **8.30 ms** (**2.67x** faster than C `22.14 ms`, **4.12x** Rust `34.15 ms`, **5.32x** Go `44.13 ms`, **6.91x** Node `57.32 ms`, **867.17x** Python `7,193.22 ms`).
- **`akzo50` (Radau IIA 5 DAE, `#1` overall):** Alien **29.98 ms** (**1.43x** faster than C `42.83 ms`, **1.77x** Rust `53.04 ms`, **2.07x** Go `61.99 ms`, **3.01x** Node `90.13 ms`, **341.31x** Python `10,233.70 ms`).
