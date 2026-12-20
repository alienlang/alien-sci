# Physics2D lane benchmark

From the repository root after `make compiler tools`, run:

```sh
PATH="$PWD/build:$PATH" ./bench/physics2d/run.aln --out-json bench/physics2d/results.json 0 5
```

Replace `0` with an allowed idle CPU. The harness times each process from launch through checksum, with rotating language order, one CPU, GNU `time` peak RSS, and `uptime` before and after. Native builds and an ASan+UBSan+LSan C run are untimed. Set `ALIEN_CC`/`ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, or `ALIEN_OUT_JSON` to override tools or JSON output. It refuses a missing tool, failure, timeout, or checksum mismatch in any sample. GCC uses `-O3 -march=native -ffp-contract=off` for comparison without contraction. Checked-in pinned measurements live in [`results.json`](results.json).

The 500 bodies are four static walls and 124 lanes, each with a falling disk, a tumbling box, a static constraint anchor, and a constrained disk. Distance rods and revolute pins alternate. All arms integrate 500 steps at 1/60 second with eight velocity and four position passes. They compute bounds for rotating boxes, sweep candidate AABBs, and solve contact and joint loads. Disk-floor impacts are the only contacts in this fixture. The boxes tumble in free flight, and the joints constrain center anchors. The C, Rust, Go, Node and Python ports specialize to these paths; Alien runs the general engine with internal runtime-guarded fast paths (for example, static-A / center-anchored dynamic-B joints and unrotated box-disk contacts) that fall back to the general solver whenever preconditions do not hold. These are workload numbers, not a comparison of six general-purpose engines or a benchmark of polygon manifold clipping.

The checksum visits `(x, y, angle, vx, vy, omega)` for every body in ID order. It rounds each scalar to the nearest `1e-6` (ties away from zero) and folds the integers modulo `2^32` using `h = h * 65599 + q`. All arms must print `3225510397`. Exact, unquantized cross-mode SHA-256 is tested separately by the conformance suite.

## Latest Verified Results (CPU 74, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan Clean, All 6 Arms `med/min <= 1.122`)

- **`lane_500` (`1/1 = 100% #1` on wall time, exact checksum `3225510397`):** Alien `-O2` **8.00 ms**, beating Rust `-O` `15.25 ms` (**1.91x**), C `-O3 -march=native` `20.62 ms` (**2.58x**), Go `26.60 ms` (**3.32x**), Node V8 `118.21 ms` (**14.78x**), and Python `492.60 ms` (**61.58x**). Peak RSS: Alien `2,656 KiB` (`1.95x` of C `1,360 KiB` and `1.99x` of Rust `1,332 KiB`; `2.52x` smaller than Go `6,696 KiB`, `4.08x` smaller than Python `10,824 KiB`, `24.15x` smaller than Node V8 `64,148 KiB`).
