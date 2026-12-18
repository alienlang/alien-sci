# Control Theory, DARE/LQR & ADMM MPC Benchmark

From the repository root, with the native tools built and `alien-run` on `PATH`:

```sh
ALIEN_BENCH_CPU=0 ALIEN_BENCH_ROUNDS=7 ./bench/control/run.aln
```

Choose a quiet CPU in your process's allowed mask. The runner logs `uptime`, pins each child to that CPU, sets numerical and Go thread limits to one, discards one warm-up round, and rotates the arm order for subsequent rounds. The reported medians are process wall times, including startup, fixture assembly, solving, and checksum. They exclude compiler time and the separate C sanitizer run. Use `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, or `ALIEN_SANITIZER_CC` to select specific installed tools. Point Node and Python at their actual interpreters if the default executable is a site wrapper.

- **`dare`:** 100 distinct 8-state, 3-input coupled discrete systems solved via Structure-Preserving Doubling (SDA) for DARE/DLQR synthesis. Fold all 2,400 optimal feedback gain entries rounded to `1e-6`.
- **`mpc`:** 400 receding-horizon steps of box-constrained linear MPC on the ZOH-discretized 4-state cart-pole inverted pendulum (horizon `N = 15`, active input bounds `|u| <= 4.5` and state bounds `|x| <= 0.6`, `|theta| <= 0.30`, half-bounded velocities, terminal cost `P_N` from DARE, periodic alternating disturbances every 40 steps). Fold `u0` and all 4 state components rounded to `1e-5` at every step.
- **`bode`:** Ten ZOH `c2d` [6/6] Pade matrix exponentials (`dt = 0.01..0.10`) plus a 1,000-frequency log-spaced (`0.1..1,000 rad/s`) 8-state 3x3 MIMO complex Bode sweep. Fold `Ad`, `Bd`, and all 9 complex transfer entries rounded to `1e-6`.

## Matched Algorithm & Reference Results

Every arm runs the same numerical algorithm and folds quantized outputs into a fixed 31-bit rolling checksum; any mismatch aborts the run. On `mpc`, all six arms use identical pre-stabilized condensing (`u_k = -K x_k + v_k` with the DARE gain `K`), scalar cost scaling, row-normalized constraints, warm-started over-relaxed ADMM (`alpha = 1.6`, `sigma = 1e-6`), OSQP-style relative stopping (`rp/ps <= 1e-8`, `rd/ds <= 1e-8`), and identical adaptive `rho` updates every 50 iterations (up to 40 adaptations, trigger `> 2.5*rho` or `< 0.4*rho`). Across all six arms, the 400-step MPC trajectory executes the exact same 22 active ADMM solves totaling 1,965 iterations.

C (`-O3 -march=native -ffp-contract=off`, verified under ASan+UBSan+LSan), Rust (`-C opt-level=3 -C target-cpu=native`), Go, and Node V8 independently implement SDA, pre-stabilized adaptive-`rho` ADMM MPC, [6/6] Pade `c2d`, and complex LU MIMO Bode sweeps. Python/NumPy uses LAPACK/BLAS via `numpy.linalg` with the same SDA and adaptive-`rho` ADMM loops. Alien runs its full certified pure library (`control_num`, `control_ss`, `control_lqr`, `control_mpc`), including PSD/SPD validation, Riccati residual and Schur-stability proofs, Bode dB/phase conversion, and frequency-response residual verification. No external compiler or NumPy code is used by the Alien library itself.

Verified 11-round pinned medians on an x86-64 Linux host (`results.json`, pinned CPU 102, process wall time including ELF startup, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.9.25 / NumPy 2.0.2, verified under Clang 21.1.0 C ASan+UBSan+LSan; Alien `med/min = 1.053` on `dare`, `1.119` on `mpc`, `1.110` on `bode`):

- **`dare` (noise-margin near-tie vs C; beats Rust, Go, Node, Python):**
  - **Alien -O2 (ms):** **6.26** (min `5.950 ms`; median `1.033x` vs C `6.47 ms`, while C's fastest sample `5.558 ms` beats Alien's `5.950 ms`; beats Rust **1.41x** and Go **1.92x** while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications)
  - **C -O3 (ms):** 6.47 (min `5.558 ms`)
  - **Rust -O3 (ms):** 8.80
  - **Go (ms):** 12.04
  - **Node V8 (ms):** 75.94
  - **Python/NumPy (ms):** 119.02
  - **Checksum:** `64219031`
- **`mpc` (noise-margin near-tie vs C; beats Rust, Go, Node, Python):**
  - **Alien -O2 (ms):** **7.26** (min `6.486 ms`, `med/min = 1.119`; median `1.037x` vs C `7.53 ms` [min `6.977 ms`], within the run's noise band; beats Rust **1.16x** and Go **1.31x**)
  - **C -O3 (ms):** 7.53
  - **Rust -O3 (ms):** 8.40
  - **Go (ms):** 9.53
  - **Node V8 (ms):** 113.35
  - **Python/NumPy (ms):** 127.13
  - **Checksum:** `1998891979`
- **`bode` (within-3% / noise-margin near-tie vs Rust/C; beats Go, Node, Python):**
  - **Alien -O2 (ms):** **5.92** (min `5.332 ms`, `med/min = 1.110`; median `1.028x` vs Rust `6.08 ms` [min `5.599 ms`] and `1.038x` vs C `6.14 ms` [min `5.803 ms`], within the run's noise band; beats Go **1.11x**, Node `96.20 ms`, and Python/NumPy `99.54 ms`)
  - **C -O3 (ms):** 6.14
  - **Rust -O3 (ms):** 6.08
  - **Go (ms):** 6.57
  - **Node V8 (ms):** 96.20
  - **Python/NumPy (ms):** 99.54
  - **Checksum:** `1280334034`

Summary:
- **Within-3% / noise-margin near-tie vs C/Rust (`Active WIP` for decisive `#1` separation):** Alien leads on median across all 3 workloads (`2.8%-3.8%` margins) while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications that the C/Rust baselines omit, but the margins sit inside the `1.110-1.119` Alien `med/min` noise band (and C holds the fastest individual `dare` sample at `5.558` vs `5.950 ms`).
