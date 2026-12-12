# Articulated robotics benchmark

Run `./bench/robo/run.aln <scratch-parent> <cpu-index> [rounds] [out-json]` from the repository root after building the native tools. The default output is [`results.json`](results.json). The runner uses one pinned CPU and rotates arm order across three rounds. Set `ROBO_CC`, `ROBO_SAN_CC`, `ROBO_RUSTC`, `ROBO_GO`, `ROBO_NODE`, or `ROBO_PYTHON` to select explicit native executables. Python requires NumPy; sanitizer validation requires a Clang installation with compiler-rt.

The three workloads use binary64 geometry and torques:

1. A mixed revolute/prismatic 18-DOF binary tree, with 10,000 calls each to RNEA and dense CRBA on varied joint states.
2. The same 18-DOF tree over a continuous 5,000-step RK4 trajectory. Each step uses four ABA solves (20,000 in total).
3. A redundant 7-DOF arm, solving 200 distinct reachable 6D targets from a common bent seed. Both position and rotation errors must be at most `1e-10`.

C, Rust, Go and Node use translations of the same reference loops in `baseline.py`; the Python arm runs those loops over NumPy-allocated binary64 storage. Alien calls the checked library API. The arithmetic algorithms, fixtures and lane order are matched; the reference uses packed scratch arrays and fixed model dimensions, while Alien also runs its public input validation. Python times are for the scalar loop workload, not NumPy/BLAS batched equivalents. C uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`, and Node warms up in the measured process before its timed pass. The sanitizer build is untimed.

Each workload reduces all output lanes in a fixed weighted order, then truncates the sum at `10^-6`. The IK reduction uses the realized end-effector pose rather than the nonunique redundant joint solution. The runner rejects any disagreement in these quantized checksums. The exact-precision numerical tests are separate from the timings.

## Latest Verified Results (CPU 64, 3 Rounds, Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **18-DOF RNEA + CRBA (`w0`, `#1` overall):** Alien **56.10 ms** (beats C `59.82 ms`, Rust `72.73 ms`, Go `107.50 ms`, Node `224.58 ms`, Python `15,589 ms`) via zero-spill column-wise exact block-3x3 Featherstone inertia transform (`tadd-m-tmp!`/`tadd-b-tmp!`/`tadd-a-tmp!`/`tadd-h-tmp!`/`tadd-mh!`/`tadd-da!`), precomputed spatial inertias in `write-bias!`/`add-ia!`, param-0 `!f64-vec` threading, 256-bit AVX2 `copy-f64!`, and `i32-vec` topology table (zero `rt_b_i64_vec_ref` calls).
- **18-DOF ABA + RK4 rollout (`w1`, Active WIP, within 1.1% of C):** Alien **92.62 ms** (beats Rust `130.07 ms`, Go `186.79 ms`, Node `415.02 ms`, Python `28,560 ms`; vs C `91.60 ms`) using the matched generic exact Featherstone spatial inertia transform and symmetric 21-multiply `rank1-apply!`.
- **7-DOF damped least-squares IK (`w2`, Active WIP):** Alien **1.56 ms** in the combined harness (standalone `1.36-1.45 ms`, unchanged vs prior library; variation reflects GC heap state left by `w0`/`w1`; single-workspace zero-per-iteration-allocation LM solver; vs Rust `0.64 ms`, C `0.77 ms`, Go `1.10 ms`, Node `3.85 ms`, Python `112.0 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Multi-buffer PTW, hardware FMA3, and fixed-offset scratch BCE (`w1`, `w2`):** remaining gaps on `w1` (`92.62 ms` vs C `91.60 ms`) and `w2` (`1.56 ms` vs Rust `0.64 ms` and C `0.77 ms`) stem from per-store bounds checks on flat scratch buffers and lack of hardware FMA3 contraction on scalar 3x3 / 6x6 blocks. Compiler bounds-check elimination on fixed-offset scratch accesses and direct hardware FMA3 lowering remain Active WIP.
