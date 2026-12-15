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

## Latest Verified Results (4/4 #1 Clean Sweep; CPU 64, 5 Rounds, GCC 15.2.1 & Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **`vdp` (Radau IIA 5, `#1` overall):** Alien **2.76 ms** (**1.53x** faster than C `4.23 ms`, **1.64x** Go `4.53 ms`, **1.67x** Rust `4.60 ms`, **2.30x** Node `6.35 ms`, **229x** Python `632.50 ms`).
- **`robertson` (Radau IIA 5, `#1` overall):** Alien **0.75 ms** (**1.28x** faster than C `0.96 ms`, **1.44x** Rust `1.08 ms`, **1.71x** Go `1.28 ms`, **17.9x** Node `13.36 ms` [high JIT jitter: `min 2.02 ms`, `med/min 6.62`], **236x** Python `176.76 ms`).
- **`brusselator` (BDF 1-5, `#1` overall):** Alien **18.66 ms** (**1.18x** faster than C `22.04 ms`, **1.84x** Rust `34.35 ms`, **2.37x** Go `44.30 ms`, **3.14x** Node `58.57 ms`, **386x** Python `7,208.76 ms`).
- **`akzo50` (Radau IIA 5 DAE, `#1` overall):** Alien **37.12 ms** (**1.15x** faster than C `42.85 ms`, **1.43x** Rust `53.24 ms`, **1.69x** Go `62.67 ms`, **2.44x** Node `90.55 ms`, **278x** Python `10,310.06 ms`).
