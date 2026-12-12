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

Sample 5-round pinned medians on an x86-64 Linux host (`results.json`, single pinned CPU, process wall time including ELF startup, verified under Clang ASan+UBSan+LSan):

- **`dare`:**
  - **Alien -O2 (ms):** 10.69
  - **C -O3 (ms):** 5.04
  - **Rust -O3 (ms):** 7.75
  - **Go (ms):** 10.77
  - **Node V8 (ms):** 69.26
  - **Python/NumPy (ms):** 124.86
  - **Checksum:** `64219031`
- **`mpc`:**
  - **Alien -O2 (ms):** 8.94
  - **C -O3 (ms):** 6.69
  - **Rust -O3 (ms):** 6.99
  - **Go (ms):** 8.80
  - **Node V8 (ms):** 103.95
  - **Python/NumPy (ms):** 130.90
  - **Checksum:** `1998891979`
- **`bode`:**
  - **Alien -O2 (ms):** 6.92
  - **C -O3 (ms):** 4.88
  - **Rust -O3 (ms):** 5.13
  - **Go (ms):** 5.89
  - **Node V8 (ms):** 93.28
  - **Python/NumPy (ms):** 104.95
  - **Checksum:** `1280334034`

Open Compiler Optimization Opportunities:
- Process wall time includes ~1.7 ms ELF startup for the 1.8 MB Alien binary (vs ~1.1 ms for C), and Alien executes full PSD/SPD, Riccati residual, and Gelfand Schur-stability certifications that the C/Rust baselines omit.
- Vectorizing small fixed-size `8x8` dot products (`dot-rr` / `dot-rr4-into`) and eliminating bounds checks on `&f64-vec` countdown loops are open compiler optimization opportunities.
