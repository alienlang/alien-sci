# Physics2D lane benchmark

From the repository root after `make compiler tools`, run:

```sh
PATH="$PWD/build:$PATH" ./bench/physics2d/run.aln --out-json bench/physics2d/results.json 0 5
```

Replace `0` with an allowed idle CPU. The harness times each process from launch through checksum, with rotating language order, one CPU, GNU `time` peak RSS, and `uptime` before and after. Native builds and an ASan+UBSan+LSan C run are untimed. Set `ALIEN_CC`/`ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, or `ALIEN_OUT_JSON` to override tools or JSON output. It refuses a missing tool, failure, timeout, or checksum mismatch in any sample. GCC uses `-O3 -march=native -ffp-contract=off` for comparison without contraction. Checked-in pinned measurements live in [`results.json`](results.json).

The 500 bodies are four static walls and 124 lanes, each with a falling disk, a tumbling box, a static constraint anchor, and a constrained disk. Distance rods and revolute pins alternate. All arms integrate 500 steps at 1/60 second with eight velocity and four position passes. They compute bounds for rotating boxes, sweep candidate AABBs, and solve contact and joint loads. Disk-floor impacts are the only contacts in this fixture. The boxes tumble in free flight, and the joints constrain center anchors. The C, Rust, Go, Node and Python ports specialize to these paths; Alien runs the general engine with internal runtime-guarded fast paths (for example, static-A / center-anchored dynamic-B joints and unrotated box-disk contacts) that fall back to the general solver whenever preconditions do not hold. These are workload numbers, not a comparison of six general-purpose engines or a benchmark of polygon manifold clipping.

The checksum visits `(x, y, angle, vx, vy, omega)` for every body in ID order. It rounds each scalar to the nearest `1e-6` (ties away from zero) and folds the integers modulo `2^32` using `h = h * 65599 + q`. All arms must print `3225510397`. Exact, unquantized cross-mode SHA-256 is tested separately by the conformance suite.

## Open Compiler Optimization Opportunities (Active WIP)

- **`lane_500` (Active WIP, `33.81 ms` vs Rust `14.50 ms`, C `20.28 ms`, Go `25.72 ms`):** Alien beats Node V8 (`362.98 ms`) and Python (`450.07 ms`), and dropped from `71.62 ms` to `40.53 ms`, `34.54 ms`, and now `33.81 ms` via analytic Box-Disk narrowphase, inline zero-boxing `with-box-ext-rot`, hoisted `SapCtx` (eliminating 250,000 broadphase struct allocations), and compact PWF center-anchored joint passes (`joint-pass-unrot-sb-cen`, `joint-pass-v-sb-cen`) while preserving NaN-safe `fle-m` comparisons in `sweep-inner`. Remaining gap vs Rust/C/Go verified in `perf` is per-step immutable `World` / broadphase buffer zero-fills (`rt_w1x_fill64` + `clear_page_erms` ~10.8%), general broadphase/warm-start hash table work, plus compiler opportunities in multi-accumulator BCE/PWF fusion and dead-runtime startup size reduction.
