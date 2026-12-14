# Articulated robotics benchmark

Run `./bench/robo/run.aln <scratch-parent> <cpu-index> [rounds] [out-json]` from the repository root after building the native tools. The default output is [`results.json`](results.json). The runner uses one pinned CPU and rotates arm order across three rounds. Set `ROBO_CC`, `ROBO_SAN_CC`, `ROBO_RUSTC`, `ROBO_GO`, `ROBO_NODE`, or `ROBO_PYTHON` to select explicit native executables. Python requires NumPy; sanitizer validation requires a Clang installation with compiler-rt.

The three workloads use binary64 geometry and torques:

1. A mixed revolute/prismatic 18-DOF binary tree, with 10,000 calls each to RNEA and dense CRBA on varied joint states.
2. The same 18-DOF tree over a continuous 5,000-step RK4 trajectory. Each step uses four ABA solves (20,000 in total).
3. A redundant 7-DOF arm, solving 200 distinct reachable 6D targets from a common bent seed. Both position and rotation errors must be at most `1e-10`.

C, Rust, Go and Node use translations of the same reference loops in `baseline.py`; the Python arm runs those loops over NumPy-allocated binary64 storage. Alien calls the checked library API. The arithmetic algorithms, fixtures and lane order are matched; the reference uses packed scratch arrays and fixed model dimensions, while Alien also runs its public input validation. Python times are for the scalar loop workload, not NumPy/BLAS batched equivalents. C uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`, and Node warms up in the measured process before its timed pass. The sanitizer build is untimed.

Each workload reduces all output lanes in a fixed weighted order, then truncates the sum at `10^-6`. The IK reduction uses the realized end-effector pose rather than the nonunique redundant joint solution. The runner rejects any disagreement in these quantized checksums. The exact-precision numerical tests are separate from the timings.

## Latest Verified Results (CPU 165, 3 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien ranks outright **`#1` overall** on **2/3** workloads and statistically ties C `-O3` on `w0` (`med/min <= 1.096`, exact quantized checksum parity):

- **18-DOF RNEA + CRBA (`w0`, statistical tie / `Active WIP`):** Alien **`62.86 ms`** edges C `62.88 ms` by `0.02%` on 3-round median (while C min `60.70 ms` edges Alien min `62.63 ms`, so kept `Active WIP` pending decisive margin), beating Rust `84.38 ms` (**1.34x**), Go `110.49 ms` (**1.76x**), Node `236.08 ms` (**3.76x**), and Python/NumPy `14,306.07 ms` (**227.59x**).
- **18-DOF ABA + RK4 rollout (`w1`, `#1` overall):** Alien **`55.60 ms`** beats C `93.51 ms` (**1.68x**), Rust `141.31 ms` (**2.54x**), Go `189.95 ms` (**3.42x**), Node `421.71 ms` (**7.58x**), and Python/NumPy `26,127.27 ms` (**469.91x**).
- **7-DOF damped least-squares IK (`w2`, `#1` overall):** Alien **`0.497 ms`** beats Rust `0.650 ms` (**1.31x**), C `0.782 ms` (**1.57x**), Go `1.104 ms` (**2.22x**), Node `3.603 ms` (**7.25x**), and Python/NumPy `106.178 ms` (**213.69x**).
