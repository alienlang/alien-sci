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
  - **Alien `-O2`:** 62.46 ms (down from 75.05 ms baseline; beats Go 70.84 ms, Node 116.25 ms, Python 2,715.86 ms; trails Rust 53.38 ms and C 58.82 ms; bit-exact `54331/27166/17`, `sah_bits=4041f205ea7a094a`)
- **Path tracing 1-core (640x480, 2 spp, 52,584 tris) (Active WIP vs Rust/C):**
  - **Alien `-O2`:** 1,195.0 ms (beats Go 1,345.5 ms, Node 2,989.1 ms, Python 64,996.5 ms; trails Rust 1,137.1 ms and C 1,162.8 ms)
- **Path tracing 8-core (640x480, 2 spp, 52,584 tris) (Active WIP vs C/Rust):**
  - **Alien `-O2`:** 181.0 ms (beats Go 193.6 ms, Node 652.3 ms, Python 12,224.7 ms; trails C 163.0 ms and Rust 177.1 ms)

## Implementation Highlights & Open Compiler Optimization Opportunities

- **`bvh_build_50k` optimizations landed (`lib/bvh_build.aln`):** Pre-cleared branchless 3-axis binning (`bin-records-all3` with inline `bin-add-one-m`), parent-forwarded child boxes from `sweep-left-unit`/`sweep-right-unit` (eliminating `node-bounds-loop` on all SAH children), 4-GPR zero-TLS-spill 2-sided Hoare `partition` with exact `(c - lo)*k < split` float test, 5-arg zero-mutual-recursion exact `cnt == 2` SAH fast path (`split-two-plan`), single-pass 8-octant `skip-loop-all8`, and fused `fill-records-mesh` (dropping intermediate 2.4 MB box allocation).
- **`bvh_build_50k` (Active WIP):** `perf` shows `bin-records-all3` (31.9%) still spills XMM temporaries across 3 inlined axis bin updates; better XMM live-range splitting and hoisted bounds/writable proofs across small `f64-vec-set` chains remain open compiler opportunities to overtake C and Rust.
- **`render_1c` / `render_8c` (Active WIP):** Multi-core scaling from 1c to 8c is 6.60x; reducing worker-band allocation traffic in `pmap-vec` and scalar ray-box register spills remains an open compiler opportunity.
