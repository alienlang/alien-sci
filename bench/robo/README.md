# Articulated robotics benchmark

Run `./bench/robo/run.aln <scratch-parent> <cpu-index> [rounds] [out-json]` from the repository root after building the native tools. The default output is [`results.json`](results.json). The runner uses one pinned CPU and rotates arm order across three rounds. Set `ROBO_CC`, `ROBO_SAN_CC`, `ROBO_RUSTC`, `ROBO_GO`, `ROBO_NODE`, or `ROBO_PYTHON` to select explicit native executables. Python requires NumPy; sanitizer validation requires a Clang installation with compiler-rt.

The three workloads use binary64 geometry and torques:

1. A mixed revolute/prismatic 18-DOF binary tree, with 10,000 calls each to RNEA and dense CRBA on varied joint states.
2. The same 18-DOF tree over a continuous 5,000-step RK4 trajectory. Each step uses four ABA solves (20,000 in total).
3. A redundant 7-DOF arm, solving 200 distinct reachable 6D targets from a common bent seed. Both position and rotation errors must be at most `1e-10`.

C, Rust, Go and Node use translations of the same reference loops in `baseline.py`; the Python arm runs those loops over NumPy-allocated binary64 storage. Alien calls the checked library API. The arithmetic algorithms, fixtures and lane order are matched; the reference uses packed scratch arrays and fixed model dimensions, while Alien also runs its public input validation. Python times are for the scalar loop workload, not NumPy/BLAS batched equivalents. C uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`, and Node warms up in the measured process before its timed pass. The sanitizer build is untimed.

Each workload reduces all output lanes in a fixed weighted order, then truncates the sum at `10^-6`. The IK reduction uses the realized end-effector pose rather than the nonunique redundant joint solution. The runner rejects any disagreement in these quantized checksums. The exact-precision numerical tests are separate from the timings.

## Latest Verified Results (CPU 32, C ASan+UBSan+LSan Clean)

- **18-DOF ABA + RK4 rollout (`w1`):** Alien **85.38 ms** (`#1` overall; beats C `91.85 ms`, Rust `130.62 ms`, Go `187.57 ms`, Node `414.40 ms`, Python `28,455 ms`) via exact pure-translation (`tadd-id!`) and single-axis rotation (`tadd-rx!`/`tadd-ry!`/`tadd-rz!`) spatial inertia transforms.
- **18-DOF RNEA + CRBA (`w0`):** Alien **71.70 ms** (vs C `59.89 ms`, Rust `72.78 ms`, Go `108.16 ms`).
- **7-DOF damped least-squares IK (`w2`):** Alien **1.166 ms** (single-workspace zero-per-iteration-allocation LM solver, branchless 4-lane IEEE-754 finiteness check; vs Rust `0.642 ms`, C `0.765 ms`, Go `1.124 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Multi-buffer PTW and XMM register pressure (`w0`, `w2`):** remaining gaps vs C/Rust on `w0` and `w2` stem from per-store bounds checks across flat 6x6 Gram / 3x3 inertia updates and stack spilling in large unrolled 6x6 Cholesky blocks. Compiler bounds-check elimination on fixed-offset scratch accesses and live-range splitting are Active WIP.
