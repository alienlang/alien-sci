# Multi-Bounce Mesh Path Tracing & SAH BVH Benchmark

Cross-language benchmark comparing Alien `-O2` (`mesh`, `bvh`, `raytrace`; 8-core via `pmap-vec`) against C (`gcc -O3 -march=native -ffp-contract=off -pthread`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go (`go build`), Node.js (V8 `worker_threads`), and Python (`multiprocessing`).

## Running

```sh
PATH="$PWD/build:$PATH" ./bench/raytrace/run.aln --out-json bench/raytrace/results.json /tmp/raytrace_bench 5 2 24 24-31
```

Pass `--out-json <path>` (or set `ALIEN_OUT_JSON`) to write structured JSON results. Tool overrides are `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_SANITIZER_CC`. Every arm reads the same binary STL geometry, must reproduce exact BVH statistics (`54331/27166/17`, SAH bits `4041f205ea7a094a`) and bit-identical 640x480 RGBA pixels (SHA-256 `db27002aecb5328e6cf5855ed60dfe6ab9364d0797cc3278d4cee9a17c71af52`), and the C arm is checked under ASan+UBSan+LSan before timing.

## Reference Results (7 Interleaved Rounds, Pinned Cores)

Checked-in measurements live in [`results.json`](results.json) (CPU 152 for 1-core, CPUs 152-159 for 8-core, 7 interleaved rounds, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10, `clang 21.1.0` C ASan+UBSan+LSan clean):

- **Path tracing 1-core (640x480, 2 spp, 52,584 tris) (`#1` across all 6 languages!):**
  - **Alien `-O2`:** **948.4 ms** (`#1`, down from 1,235.1 ms baseline; beats Rust 969.6 ms, C 1,026.6 ms, Go 1,152.2 ms, Node 2,294.5 ms, Python 54,090.3 ms; bit-exact `rgba_sha256=db27002aecb5328e6cf5855ed60dfe6ab9364d0797cc3278d4cee9a17c71af52`)
- **Path tracing 8-core (640x480, 2 spp, 52,584 tris) (Active WIP vs Rust; beats C/Go/Node/Python):**
  - **Alien `-O2`:** **161.4 ms** (down from 204.5 ms baseline; beats C 170.2 ms by 1.05x, Go 192.2 ms, Node 647.7 ms, Python 10,988.6 ms; trails Rust 153.2 ms; 5.88x scaling across 8 logical cores)
- **SAH BVH build (50,000-triangle torus, 16 bins) (Active WIP vs Rust/C):**
  - **Alien `-O2`:** 55.74 ms (down from 63.70 ms baseline; within 1.3% of C 55.01 ms; beats Go 63.18 ms, Node 103.75 ms, Python 2,348.50 ms; trails Rust 48.96 ms; bit-exact `54331/27166/17`, `sah_bits=4041f205ea7a094a`)

## Implementation Highlights & Open Compiler Optimization Opportunities

- **`render_1c` & `render_8c` optimizations landed (`lib/raytrace.aln`):** Strictly self-tail-recursive, zero-boxing traversal (`rt-trav-closest-fast` / `rt-leaf-closest` and `rt-trav-any-fast` / `rt-leaf-any`, O(1) stack on Wasm32 `--wasm-no-tail-call` verified up to 40,000 adversarial stacked triangles) keeping all 6 ray floats `(ox..iz)` pinned in `xmm0..xmm5` with zero live XMM registers across leaf calls, interleaved constant-offset `slab-overlaps-fast` (`<= 10` live `f64`s triggering 1-check Window BCE), single-load packed 60-bit node metadata (`nm64`), and bottom-to-top contiguous band scheduling in `render-rgba-par`.
- **`render_8c` (Active WIP vs Rust):** Alien beats C (`161.4` vs `170.2 ms`) and scales `5.88x` across 8 logical cores; worker-band `pmap-vec` synchronization/allocation overhead accounts for the remaining `~8 ms` gap to Rust (`153.2 ms`).
- **`bvh_build_50k` (Active WIP):** Pre-cleared branchless 3-axis binning (`bin-records-all3`) and `4aef015bc` auto-vectorization/unboxing brought Alien to 55.74 ms (vs C 55.01 ms, Rust 48.96 ms); XMM live-range splitting across the 3 inlined axis bin updates remains an open compiler opportunity to overtake Rust.
