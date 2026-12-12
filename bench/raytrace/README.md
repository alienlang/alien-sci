# Multi-Bounce Mesh Path Tracing & SAH BVH Benchmark

Cross-language benchmark comparing Alien `-O2` (`mesh`, `bvh`, `raytrace`; 8-core via `pmap-vec`) against C (`gcc -O3 -march=native -ffp-contract=off -pthread`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go (`go build`), Node.js (V8 `worker_threads`), and Python (`multiprocessing`).

## Running

```sh
PATH="$PWD/build:$PATH" ./bench/raytrace/run.aln --out-json bench/raytrace/results.json /tmp/raytrace_bench 5 2 24 24-31
```

Pass `--out-json <path>` (or set `ALIEN_OUT_JSON`) to write structured JSON results. Tool overrides are `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_SANITIZER_CC`. Every arm reads the same binary STL geometry, must reproduce exact BVH statistics (`54331/27166/17`, SAH bits `4041f205ea7a094a`) and bit-identical 640x480 RGBA pixels (SHA-256 `db27002aecb5328e6cf5855ed60dfe6ab9364d0797cc3278d4cee9a17c71af52`), and the C arm is checked under ASan+UBSan+LSan before timing.

## Reference Results (5 Interleaved Rounds, Pinned Cores)

Checked-in measurements live in [`results.json`](results.json) (CPU 24 for 1-core, CPUs 24-31 for 8-core, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10, C ASan+UBSan+LSan clean):

- **Path tracing 1-core (640x480, 2 spp, 52,584 tris):**
  - **Alien `-O2`:** 975.1 ms (#1; Rust 977.7 ms, C 1,022.4 ms, Go 1,153.0 ms, Node 2,326.3 ms, Python 54,786.9 ms)
- **Path tracing 8-core (640x480, 2 spp, 52,584 tris) (Active WIP vs Rust):**
  - **Alien `-O2`:** 173.6 ms (beats C 174.6 ms, Go 192.1 ms, Node 647.2 ms, Python 10,965.6 ms; trails Rust 152.7 ms)
- **SAH BVH build (50,000-triangle torus, 16 bins) (Active WIP vs Rust/C/Go):**
  - **Alien `-O2`:** 75.05 ms (beats Node 102.29 ms, Python 2,358.16 ms; trails Rust 48.77 ms, C 54.45 ms, Go 62.97 ms)

## Open Compiler Optimization Opportunities

- **`render_8c` (Active WIP):** Multi-core scaling from 1c to 8c is 5.62x vs Rust's 6.40x due to per-band synchronization and heap allocation traffic in `pmap-vec`; reducing worker-band allocation overhead will close the remaining gap to Rust.
- **`bvh_build_50k` (Active WIP):** The recursive SAH binning and partition loops in `lib/bvh.aln` incur per-call `pwf` writability checks and bounds checks on small private `def-` helpers; inter-procedural `pwf` propagation and helper inlining will close the gap to C and Rust.
