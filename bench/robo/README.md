# Articulated robotics benchmark

Run `./bench/robo/run.aln <scratch-parent> <cpu-index> [rounds] [out-json]` from the repository root after building the native tools. The default output is [`results.json`](results.json). The runner uses one pinned CPU and rotates arm order across three rounds. Set `ROBO_CC`, `ROBO_SAN_CC`, `ROBO_RUSTC`, `ROBO_GO`, `ROBO_NODE`, or `ROBO_PYTHON` to select explicit native executables. Python requires NumPy; sanitizer validation requires a Clang installation with compiler-rt.

The three workloads use binary64 geometry and torques:

1. A mixed revolute/prismatic 18-DOF binary tree, with 10,000 calls each to RNEA and dense CRBA on varied joint states.
2. The same 18-DOF tree over a continuous 5,000-step RK4 trajectory. Each step uses four ABA solves (20,000 in total).
3. A redundant 7-DOF arm, solving 200 distinct reachable 6D targets from a common bent seed. Both position and rotation errors must be at most `1e-10`.

C, Rust, Go and Node use translations of the same reference loops in `baseline.py`; the Python arm runs those loops over NumPy-allocated binary64 storage. Alien calls the checked library API. The arithmetic algorithms, fixtures and lane order are matched; the reference uses packed scratch arrays and fixed model dimensions, while Alien also runs its public input validation. Python times are for the scalar loop workload, not NumPy/BLAS batched equivalents. C uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`, and Node warms up in the measured process before its timed pass. The sanitizer build is untimed.

Each workload reduces all output lanes in a fixed weighted order, then truncates the sum at `10^-6`. The IK reduction uses the realized end-effector pose rather than the nonunique redundant joint solution. The runner rejects any disagreement in these quantized checksums. The exact-precision numerical tests are separate from the timings.

## Latest Verified Results (CPU 40, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (all 18 arms `med/min <= 1.102`, max Alien `1.034`, `1.61x` equal-suite geomean vs best native, exact quantized checksum parity):

- **18-DOF RNEA + CRBA (`w0`, `#1` overall):** Alien **`33.36 ms`** beats C `60.50 ms` (**1.81x**), Rust `75.68 ms` (**2.27x**), Go `108.99 ms` (**3.27x**), Node `232.41 ms` (**6.97x**), and Python `13,510.98 ms` (**404.98x**).
- **18-DOF ABA + RK4 rollout (`w1`, `#1` overall):** Alien **`50.47 ms`** beats C `92.28 ms` (**1.83x**), Rust `137.83 ms` (**2.73x**), Go `188.69 ms` (**3.74x**), Node `415.35 ms` (**8.23x**), and Python `24,478.23 ms` (**485.03x**).
- **7-DOF damped least-squares IK (`w2`, `#1` overall):** Alien **`0.504 ms`** beats Rust `0.633 ms` (**1.26x**), C `0.771 ms` (**1.53x**), Go `1.127 ms` (**2.24x**), Node `3.647 ms` (**7.24x**), and Python `100.610 ms` (**199.64x**).
