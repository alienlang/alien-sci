# Multi-Bounce Mesh Path Tracing & SAH BVH Benchmark

Cross-language benchmark comparing Alien `-O2` (`mesh`, `bvh`, `raytrace`; 8-core via `pmap-vec`) against C (`gcc -O3 -march=native -ffp-contract=off -pthread`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go (`go build`), Node.js (V8 `worker_threads`), and Python (`multiprocessing`).

## Running

```sh
PATH="$PWD/build:$PATH" ./bench/raytrace/run.aln --out-json bench/raytrace/results.json /tmp/raytrace_bench 5 2 24 24-31
```

Pass `--out-json <path>` (or set `ALIEN_OUT_JSON`) to write structured JSON results. Tool overrides are `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_SANITIZER_CC`. Every arm reads the same binary STL geometry, must reproduce exact BVH statistics (`54331/27166/17`, SAH bits `4041f205ea7a094a`) and bit-identical 640x480 RGBA pixels (SHA-256 `db27002aecb5328e6cf5855ed60dfe6ab9364d0797cc3278d4cee9a17c71af52`), and the C arm is checked under ASan+UBSan+LSan before timing.

## Reference Results (5 Interleaved Rounds, Pinned Cores)

Checked-in measurements live in [`results.json`](results.json) (CPU 0 for 1-core, CPUs 0-7 for 8-core, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10, Clang 21.1.0 C ASan+UBSan+LSan clean):

- **SAH BVH build (50,000-triangle torus, 16 bins) (Active WIP vs Rust/C):**
  - **Alien `-O2`:** 63.70 ms (down from 75.05 ms baseline; beats Go 70.94 ms, Node 132.90 ms, Python 2,720.82 ms; trails Rust 54.84 ms and C 58.63 ms; bit-exact `54331/27166/17`, `sah_bits=4041f205ea7a094a`, verified 0/800 tree diffs vs reference across coincident/degenerate centroid meshes)
- **Path tracing 1-core (640x480, 2 spp, 52,584 tris) (Active WIP vs Rust/C):**
  - **Alien `-O2`:** 1,235.1 ms (beats Go 1,383.1 ms, Node 3,063.9 ms, Python 63,894.7 ms; trails Rust 1,173.1 ms and C 1,174.8 ms)
- **Path tracing 8-core (640x480, 2 spp, 52,584 tris) (Active WIP vs Rust/C):**
  - **Alien `-O2`:** 204.5 ms (beats Go 212.7 ms, Node 745.3 ms, Python 11,399.7 ms; trails Rust 178.4 ms and C 197.8 ms)

## Implementation Highlights & Open Compiler Optimization Opportunities

- **`bvh_build_50k` optimizations landed (`lib/bvh_build.aln`):** Pre-cleared branchless 3-axis binning (`bin-records-all3` with inline `bin-add-one-m`), parent-forwarded child boxes from `sweep-left-unit`/`sweep-right-unit` (eliminating `node-bounds-loop` on all SAH children with exact IEEE-754 SAH cost tie-breaking), 4-GPR zero-TLS-spill 1-sided partition matching reference permutation order, 5-arg zero-mutual-recursion exact `cnt == 2` SAH fast path (`split-two-plan`), single-pass 8-octant `skip-loop-all8`, small-mesh scratch sizing (dropping hostile fuzz peak RSS from 12.3 MiB to 11.6 MiB), and fused `fill-records-mesh`.
- **`bvh_build_50k` (Active WIP):** `perf` shows `bin-records-all3` (31.9%) still spills XMM temporaries across 3 inlined axis bin updates; better XMM live-range splitting and hoisted bounds/writable proofs across small `f64-vec-set` chains remain open compiler opportunities to overtake C and Rust.
- **`render_1c` / `render_8c` (Active WIP):** Multi-core scaling from 1c to 8c is 6.04x; reducing worker-band allocation traffic in `pmap-vec` and scalar ray-box register spills remains an open compiler opportunity.
