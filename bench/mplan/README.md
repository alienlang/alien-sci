# Motion planning benchmark

Run from the repository root after `make -j4 compiler tools`:

```sh
export PATH="$PWD/build:$PATH"
./bench/mplan/run.aln /tmp 0 5
```

Choose a CPU in your current affinity mask. The runner uses `taskset`, `timeout`, `uptime`, `sha256sum`, GCC, Clang, Rust, Go, Node, and Python 3 with NumPy. Override tool paths with `MPLAN_CC`, `MPLAN_SAN_CC`, `MPLAN_RUSTC`, `MPLAN_GO`, `MPLAN_NODE`, or `MPLAN_PYTHON`. Only a complete, checksum-matching run writes `results.json`. Scratch outputs go in a fresh directory under the chosen parent.

## Workloads

- **Reeds-Shepp:** 20,000 seeded start/goal/radius tuples. Every query evaluates the same 48 signed words with the six forward words as a numeric fallback. The digest covers all 20,000 shortest lengths in fixture order.
- **Informed RRT\*:** 1,500 draws for a 2D start/goal pair among 12 closed boxes. Every arm uses xorshift32, exact slab intersection, the same step and connection radius, tree rewiring with descendant cost propagation, and exact ellipsoid sampling after the first solution. The digest covers the waypoint count and every ordered waypoint of the final route.
- **Minimum snap:** 12 three-dimensional waypoints, 11 unequal durations, and fixed zero endpoint velocity, acceleration, and jerk. Each arm factors the reduced Hermite quadratic form in band storage and evaluates 1,000 triplets, cycling derivative order 0 to 4. The sample digest includes all three axes.

## Controls

`reference.py` provides the scalar Python implementation and the typed benchmark source emitted by `emit.py` for C, Rust, Go, and Node. NumPy reads the Python fixture and quantizes its results; solver control flow stays scalar in every arm. Alien calls its public library on the same binary64 data, so its timings include public validation, allocation, and result handling. The comparison arms operate on the fixed valid fixture. Timings exclude fixture I/O, startup, and digest computation. Node warms the trajectory 512 times and the full workload four times and uses unsigned 32-bit arithmetic, including `Math.imul` for its independent pose-PRNG check and checksum; no `BigInt` is used in the measured arm.

GCC uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. All arms share one pinned CPU and the first arm rotates by round. The Clang C11 build (`-Wall -Wextra -Werror`) runs the entire input with AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer before timing begins.

The runner checks the exact FNV-1a digest of signed lanes rounded to the nearest `2^-14`. This allows native libm rounding differences without hiding route, sample, or solver changes. See [`results.json`](results.json) for medians, individual nanosecond samples, the fixture SHA-256, and load before and after each round. Separately, `./tests/run_pkg_test.aln mplan` checks raw output parity across opt levels, heap modes, and targets.

## Latest Results & Open Compiler Optimization Opportunities

- **Pinned CPU 84 medians ([`results.json`](results.json), 7 rounds, all 18 arms `med/min <= 1.034` [max Alien `1.028`], GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS): 3/3 (`100%`) `#1` clean sweep (`2.18x` equal-suite geomean vs best native):**
  - **Reeds-Shepp 20,000 queries (`#1` overall):** Alien **21.21 ms** (**2.46x** vs Rust `52.12 ms`, **2.86x** vs C `60.68 ms`, **2.90x** vs Go `61.52 ms`, **4.74x** vs Node `100.57 ms`, **54.05x** vs Python `1,146.29 ms`).
  - **Informed RRT\* 1,500 draws (`#1` overall):** Alien **0.72 ms** (`724.5 us`; **3.64x** vs Rust `2.64 ms`, **4.01x** vs Go `2.90 ms`, **4.95x** vs Node `3.59 ms`, **5.32x** vs C `3.85 ms`, **180.71x** vs Python `130.92 ms`).
  - **Minimum snap 3D 12 waypoints / 1,000 samples (`#1` overall):** Alien **38.88 us** (**1.15x** vs C `44.73 us`, **1.20x** vs Rust `46.79 us`, **1.68x** vs Go `65.48 us`, **2.70x** vs Node `104.95 us`, **140.01x** vs Python `5,443.33 us`).
- **Disassembly & `perf` breakdown (`min_snap_3d_12_1000`):** Hoisted segment length invariants and XMM register-passed `(t0, t1, dts, h)` in `eval-half-loop`, 4-wide NaN-safe `batch-times-f64?`, and zero-div `c0/c1/c2` in `fill-cur3-axes` preserved exact bit-for-bit `mplan-traj-eval` parity. `perf` shows `eval-half-loop` accounts for 49% (`4,011` instructions across the 5-branch `case j` Horner dispatch with 765 stack ops because unboxed multi-value returns `(values f64 f64 f64)` currently box on call boundaries). Unboxed multi-value XMM returns and PWF/BCE across multi-branch `store3` joins remain active compiler targets.
