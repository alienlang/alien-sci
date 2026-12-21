# Multi-Bounce Mesh Path Tracing & SAH BVH Benchmark

Cross-language benchmark comparing Alien `-O2` (`mesh`, `bvh`, `raytrace`; 8-core via `pmap-vec`) against C (`gcc -O3 -march=native -ffp-contract=off -pthread`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go (`go build`), Node.js (V8 `worker_threads`), and Python (`multiprocessing`).

## Running

```sh
PATH="$PWD/build:$PATH" ./bench/raytrace/run.aln --out-json bench/raytrace/results.json /tmp/raytrace_bench 5 2 24 24-31
```

Pass `--out-json <path>` (or set `ALIEN_OUT_JSON`) to write structured JSON results. Tool overrides are `ALIEN_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_SANITIZER_CC`. Every arm reads the same binary STL geometry, must reproduce exact BVH statistics (`54331/27166/17`, SAH bits `4041f205ea7a094a`) and bit-identical 640x480 RGBA pixels (SHA-256 `db27002aecb5328e6cf5855ed60dfe6ab9364d0797cc3278d4cee9a17c71af52`), and the C arm is checked under ASan+UBSan+LSan before timing.

## Reference Results (7 Interleaved Rounds, Pinned Physical Cores, 3/3 `#1`)

Checked-in measurements live in [`results.json`](results.json) (CPU `128` for 1-core, 8 distinct physical CPUs `127-134` for 8-core, 7 interleaved rounds, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15, `clang 23.1.3` C ASan+UBSan+LSan clean; max Alien `med/min = 1.034`, max across all 18 arms `1.250`, **`1.22x`** [`1.221x`] equal-suite geomean vs best native):

- **SAH BVH build (50,000-triangle torus, 16 bins) (`#1` across all 6 languages):**
  - **Alien `-O2`:** **40.28 ms** (**1.19x** Rust `47.91 ms`, **1.25x** C `50.46 ms`, **1.43x** Go `57.80 ms`, **2.34x** Node `94.18 ms`, **53.56x** Python `2,157.64 ms`; bit-exact `54331/27166/17`, `sah_bits=4041f205ea7a094a`)
- **Path tracing 1-core (640x480, 2 spp, 52,584 tris) (`#1` across all 6 languages):**
  - **Alien `-O2`:** **818.75 ms** (**1.12x** Rust `917.99 ms`, **1.19x** C `973.40 ms`, **1.32x** Go `1,081.30 ms`, **2.68x** Node `2,192.40 ms`, **60.29x** Python `49,358.61 ms`; bit-exact `rgba_sha256=db27002aecb5328e6cf5855ed60dfe6ab9364d0797cc3278d4cee9a17c71af52`)
- **Path tracing 8-core (640x480, 2 spp, 52,584 tris) (`#1` across all 6 languages):**
  - **Alien `-O2`:** **111.72 ms** (**1.36x** Rust `152.40 ms`, **1.43x** Go `160.30 ms`, **1.48x** C `165.60 ms`, **3.70x** Node `413.60 ms`, **58.48x** Python `6,533.12 ms`; **7.33x** scaling across 8 physical cores)

## Implementation Highlights

- **`render_1c`, `render_8c` & `bvh_build_50k` (`lib/raytrace.aln`, `lib/bvh.aln`):** Strictly self-tail-recursive, zero-boxing traversal (`rt-trav-closest-fast` / `rt-leaf-closest` and `rt-trav-any-fast` / `rt-leaf-any`, O(1) stack on Wasm32 `--wasm-no-tail-call` verified up to 40,000 adversarial stacked triangles) keeping all 6 ray floats `(ox..iz)` pinned in `xmm0..xmm5` with zero live XMM registers across leaf calls, interleaved constant-offset `slab-overlaps-fast` (`<= 10` live `f64`s triggering 1-check Window BCE), single-load packed 60-bit node metadata (`nm64`), pre-cleared branchless 3-axis binning (`bin-records-all3`), and bottom-to-top contiguous band scheduling in `render-rgba-par`.
