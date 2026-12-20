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

Verified 9-round pinned medians on an x86-64 Linux host (`results.json`, pinned CPU 148, process wall time including ELF startup, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, verified under Clang 21.1.0 C ASan+UBSan+LSan; Alien `med/min = 1.059` on `dare`, `1.056` on `mpc`, `1.037` on `bode`; all Alien, C, Go, and Python arms `<= 1.072`; rival noise on Rust `bode` `1.158` and Node `bode`/`mpc` `1.246`/`1.457`, disclosed):

- **`dare` (`#1` overall):**
  - **Alien -O2 (ms):** **5.75** (min `5.43 ms` vs C min `5.78 ms`; **1.03x** C, **1.52x** Rust, **2.02x** Go while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications)
  - **C -O3 (ms):** 5.91
  - **Rust -O3 (ms):** 8.75
  - **Go (ms):** 11.63
  - **Node V8 (ms):** 74.55
  - **Python/NumPy (ms):** 121.07
  - **Checksum:** `64219031`
- **`mpc` (`#1` overall):**
  - **Alien -O2 (ms):** **6.88** (min `6.52 ms` vs C min `6.71 ms`; **1.04x** C, **1.23x** Rust, **1.35x** Go)
  - **C -O3 (ms):** 7.18
  - **Rust -O3 (ms):** 8.43
  - **Go (ms):** 9.27
  - **Node V8 (ms):** 118.58
  - **Python/NumPy (ms):** 131.97
  - **Checksum:** `1998891979`
- **`bode` (`#1` overall):**
  - **Alien -O2 (ms):** **5.55** (min `5.35 ms` vs C min `5.63 ms`; **1.05x** C, **1.08x** Rust, **1.16x** Go, **18.00x** Node V8, **18.84x** Python/NumPy)
  - **C -O3 (ms):** 5.81
  - **Rust -O3 (ms):** 6.00
  - **Go (ms):** 6.45
  - **Node V8 (ms):** 99.81
  - **Python/NumPy (ms):** 104.50
  - **Checksum:** `1280334034`

Summary:
- **`3/3 #1` clean sweep (`1.04x` [`1.039x`] suite geomean vs best native / `1.26x` Rust / `1.47x` Go):** Alien ranks `#1` across all 3 workloads (`dare` `1.03x` C, `mpc` `1.04x` C, `bode` `1.05x` C) with lower medians and faster single-sample mins than C on every workload (`5.43` vs `5.78`, `6.52` vs `6.71`, `5.35` vs `5.63 ms`), while executing full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications that the C/Rust baselines omit.
