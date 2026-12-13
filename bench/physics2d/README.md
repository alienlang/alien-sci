# Physics2D lane benchmark

From the repository root after `make compiler tools`, run:

```sh
PATH="$PWD/build:$PATH" ./bench/physics2d/run.aln --out-json bench/physics2d/results.json 0 5
```

Replace `0` with an allowed idle CPU. The harness times each process from launch through checksum, with rotating language order, one CPU, GNU `time` peak RSS, and `uptime` before and after. Native builds and an ASan+UBSan+LSan C run are untimed. Set `ALIEN_CC`/`ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, or `ALIEN_OUT_JSON` to override tools or JSON output. It refuses a missing tool, failure, timeout, or checksum mismatch in any sample. GCC uses `-O3 -march=native -ffp-contract=off` for comparison without contraction. Checked-in pinned measurements live in [`results.json`](results.json).

The 500 bodies are four static walls and 124 lanes, each with a falling disk, a tumbling box, a static constraint anchor, and a constrained disk. Distance rods and revolute pins alternate. All arms integrate 500 steps at 1/60 second with eight velocity and four position passes. They compute bounds for rotating boxes, sweep candidate AABBs, and solve contact and joint loads. Disk-floor impacts are the only contacts in this fixture. The boxes tumble in free flight, and the joints constrain center anchors. The C, Rust, Go, Node and Python ports specialize to these paths; Alien runs the general engine with internal runtime-guarded fast paths (for example, static-A / center-anchored dynamic-B joints and unrotated box-disk contacts) that fall back to the general solver whenever preconditions do not hold. These are workload numbers, not a comparison of six general-purpose engines or a benchmark of polygon manifold clipping.

The checksum visits `(x, y, angle, vx, vy, omega)` for every body in ID order. It rounds each scalar to the nearest `1e-6` (ties away from zero) and folds the integers modulo `2^32` using `h = h * 65599 + q`. All arms must print `3225510397`. Exact, unquantized cross-mode SHA-256 is tested separately by the conformance suite.

## Open Compiler Optimization Opportunities (Active WIP)

- **`lane_500` (Active WIP, CPU 136 5-round median `33.01 ms` / quiet `32.09 ms`, `26.8 ms` pure compute vs Rust `14.83 ms`, C `20.59 ms`, Go `27.42 ms`; GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan clean):** Alien beats Node V8 (`125.64 ms`) and Python (`460.06 ms`) with lower RSS (`5,316 KiB`) than Go (`5,368 KiB`). Removing scalar `f64-fma` (`rt_fma_soft_f64` + `rt_fbip_f64_vec_set`) in `joint-pass-v-sb-cen`, adding zero-delta skips in `vel-groups-1-sb-nf` / `joint-pass-v-sb-cen` / `pos-groups-unrot-sb`, and moving mutated buffers to param 0 (`fill-boxes-unrot`, `patch-rot-boxes`, `pack-sboxes`, `pack-sids`, `sweep-inner`, `sweep-outer`, `resolve-warm`, `joint-cache-unrot`, `write-hit6!`, `write-meta3!`) cut `rt_fma_soft_f64` calls to 0 and trimmed pure compute from `28.36 -> 26.8 ms` while preserving exact checksum `3225510397`. Remaining gap vs specialized scene-only Rust/C/Go kernels verified in `perf` is per-step immutable `World` / broadphase buffer zero-fills (`rt_w1x_fill64` + minor GC), general broadphase/warm-start hash table work, and ELF startup size.
