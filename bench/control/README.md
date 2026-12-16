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

Verified 9-round pinned medians on an x86-64 Linux host (`results.json`, pinned CPU 144, process wall time including ELF startup, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.16 / NumPy 2.5.5, verified under Clang 21.1.0 C ASan+UBSan+LSan):

- **`dare` (`Active WIP (optimization in progress)` vs C `-O3`; beats Rust/Go):**
  - **Alien -O2 (ms):** 5.24 (beats Rust **1.42x** and Go **1.99x**; trails C `4.73 ms` by `10.8%` in process wall time including ELF startup while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications)
  - **C -O3 (ms):** 4.73
  - **Rust -O3 (ms):** 7.42
  - **Go (ms):** 10.40
  - **Node V8 (ms):** 74.62
  - **Python/NumPy (ms):** 127.61
  - **Checksum:** `64219031`
- **`mpc` (`#1` by median, statistical near-tie vs C `-O3`):**
  - **Alien -O2 (ms):** **6.01** (beats C **1.01x**, Rust **1.17x**, and Go **1.33x**; sample ranges overlap with C, fastest sample Alien `5.46` vs C `5.50 ms`)
  - **C -O3 (ms):** 6.06
  - **Rust -O3 (ms):** 7.00
  - **Go (ms):** 7.99
  - **Node V8 (ms):** 120.51
  - **Python/NumPy (ms):** 136.11
  - **Checksum:** `1998891979`
- **`bode` (`#1` by median, statistical near-tie vs C `-O3`):**
  - **Alien -O2 (ms):** **4.39** (beats C `4.41 ms`, Rust `4.56 ms`, Go `5.25 ms`, Node `94.86 ms`, and Python/NumPy `107.41 ms` by median; fastest sample C `3.90` vs Alien `4.06 ms`)
  - **C -O3 (ms):** 4.41
  - **Rust -O3 (ms):** 4.56
  - **Go (ms):** 5.25
  - **Node V8 (ms):** 94.86
  - **Python/NumPy (ms):** 107.41
  - **Checksum:** `1280334034`

Open Compiler Optimization Opportunities (Active WIP):
- `mpc` (`6.01` vs C `6.06 ms`) and `bode` (`4.39` vs C `4.41` / Rust `4.56 ms`) lead by median across all 6 arms while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications that the C/Rust baselines omit.
- Closing the remaining `dare` process-wall gap (`5.24` vs C `4.73 ms`) remains Active WIP.
