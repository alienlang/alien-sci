# Articulated robotics benchmark

Run `./bench/robo/run.aln <scratch-parent> <cpu-index> [rounds] [out-json]` from the repository root after building the native tools. The default output is [`results.json`](results.json). The runner uses one pinned CPU and rotates arm order across three rounds. Set `ROBO_CC`, `ROBO_SAN_CC`, `ROBO_RUSTC`, `ROBO_GO`, `ROBO_NODE`, or `ROBO_PYTHON` to select explicit native executables. Python requires NumPy; sanitizer validation requires a Clang installation with compiler-rt.

The three workloads use binary64 geometry and torques:

1. A mixed revolute/prismatic 18-DOF binary tree, with 10,000 calls each to RNEA and dense CRBA on varied joint states.
2. The same 18-DOF tree over a continuous 5,000-step RK4 trajectory. Each step uses four ABA solves (20,000 in total).
3. A redundant 7-DOF arm, solving 200 distinct reachable 6D targets from a common bent seed. Both position and rotation errors must be at most `1e-10`.

C, Rust, Go and Node use translations of the same reference loops in `baseline.py`; the Python arm runs those loops over NumPy-allocated binary64 storage. Alien calls the checked library API. The arithmetic algorithms, fixtures and lane order are matched; the reference uses packed scratch arrays and fixed model dimensions, while Alien also runs its public input validation. Python times are for the scalar loop workload, not NumPy/BLAS batched equivalents. C uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`, and Node warms up in the measured process before its timed pass. The sanitizer build is untimed.

Each workload reduces all output lanes in a fixed weighted order, then truncates the sum at `10^-6`. The IK reduction uses the realized end-effector pose rather than the nonunique redundant joint solution. The runner rejects any disagreement in these quantized checksums. The exact-precision numerical tests are separate from the timings.

## Latest Verified Results (CPU 145, 3 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **18-DOF ABA + RK4 rollout (`w1`, `#1` overall):** Alien **78.78 ms (`#1`)** (beats C `93.45 ms` by `1.19x`, Rust `133.39 ms` by `1.69x`, Go `190.01 ms`, Node `468.29 ms`, Python `25,414 ms`) using the matched generic exact Featherstone spatial inertia transform and symmetric 21-multiply `rank1-apply!`.
- **18-DOF RNEA + CRBA (`w0`, Active WIP vs C):** Alien **64.37 ms** (beats Rust `76.25 ms`, Go `110.85 ms`, Node `241.78 ms`, Python `14,200 ms`; trails C `60.51 ms` = `1.06x`, an Alien regression from prior checked-in runs where `w0` led C).
- **7-DOF damped least-squares IK (`w2`, Active WIP vs Rust/C):** Alien **0.88 ms** (beats Go `1.13 ms`, Node `4.09 ms`, Python `101.98 ms`; trails Rust `0.67 ms` and C `0.78 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Multi-buffer PTW, hardware FMA3, and fixed-offset scratch BCE (`w0`, `w2`):** remaining gaps on `w0` (`64.37 ms` vs C `60.51 ms`) and `w2` (`0.88 ms` vs Rust `0.67 ms` and C `0.78 ms`) stem from per-store bounds checks on flat scratch buffers and lack of hardware FMA3 contraction on scalar 3x3 / 6x6 blocks. Compiler bounds-check elimination on fixed-offset scratch accesses and direct hardware FMA3 lowering remain Active WIP.
