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

Verified 9-round pinned medians on an x86-64 Linux host (`results.json`, pinned CPU 150, process wall time including ELF startup, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, verified under Clang 21.1.0 C ASan+UBSan+LSan; Alien `med/min = 1.071` on `dare`, `1.127` on `mpc`, `1.042` on `bode`; rival noise on C `dare` `1.194` and Node `mpc` `1.404`, disclosed):

- **`dare` (leads median by `1.07x` vs C; overlapping min sample; beats Rust, Go, Node, Python):**
  - **Alien -O2 (ms):** **6.04** (min `5.64 ms`; median `1.074x` vs C `6.49 ms`, while C's fastest sample `5.43 ms` beats Alien's `5.64 ms`; beats Rust **1.41x** and Go **1.95x** while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications)
  - **C -O3 (ms):** 6.49 (min `5.43 ms`)
  - **Rust -O3 (ms):** 8.51
  - **Go (ms):** 11.79
  - **Node V8 (ms):** 75.70
  - **Python/NumPy (ms):** 121.78
  - **Checksum:** `64219031`
- **`mpc` (noise-margin near-tie vs C; beats Rust, Go, Node, Python):**
  - **Alien -O2 (ms):** **7.40** (min `6.57 ms`, `med/min = 1.127`; median `1.009x` vs C `7.47 ms` [min `6.92 ms`], within the run's noise band; beats Rust **1.11x** and Go **1.29x**)
  - **C -O3 (ms):** 7.47
  - **Rust -O3 (ms):** 8.18
  - **Go (ms):** 9.57
  - **Node V8 (ms):** 118.56
  - **Python/NumPy (ms):** 131.21
  - **Checksum:** `1998891979`
- **`bode` (leads median by `1.07x` vs Rust / `1.08x` vs C; beats Go, Node, Python):**
  - **Alien -O2 (ms):** **5.54** (min `5.31 ms`, `med/min = 1.042`; median `1.070x` vs Rust `5.92 ms` [min `5.26 ms`] and `1.078x` vs C `5.97 ms` [min `5.54 ms`]; beats Go **1.19x**, Node `98.50 ms`, and Python/NumPy `102.05 ms`)
  - **C -O3 (ms):** 5.97
  - **Rust -O3 (ms):** 5.92
  - **Go (ms):** 6.57
  - **Node V8 (ms):** 98.50
  - **Python/NumPy (ms):** 102.05
  - **Checksum:** `1280334034`

Summary:
- **`3/3` lowest medians (`1.05x` suite geomean vs best native; `mpc` noise-margin near-tie vs C):** Alien leads on median across all 3 workloads (`+7.4%` on `dare`, `+7.0%` vs Rust / `+7.8%` vs C on `bode`, `+0.9%` on `mpc`) while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications that the C/Rust baselines omit; `mpc` (`7.40` vs C `7.47 ms`) remains inside the `1.127` Alien `med/min` noise band (and C/Rust hold slightly lower single-sample mins on `dare`/`bode`).
