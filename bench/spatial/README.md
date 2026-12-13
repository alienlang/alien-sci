# Spatial Indexing & Exact 2D Polygon Boolean Benchmark

From the repository root, build the native compiler and tools with `make -j4 compiler tools`, put `build/` on `PATH`, and run:

```sh
./bench/spatial/run.aln /tmp 2 5
```

The runner builds all six arms into a private scratch directory, generates one shared little-endian binary64 fixture (`263,200` doubles, ~2.0 MiB), verifies the C arm under ASan + UBSan + LSan (`-fsanitize=address,undefined,leak -fno-sanitize-recover=all`), pins every process to the same logical CPU (`taskset -c`), rotates arm order across interleaved rounds, logs `uptime` before and after each round, and rejects any sample whose three quantized checksums deviate.

Override tool paths via `SPATIAL_CC`, `SPATIAL_SAN_CC`, `SPATIAL_RUSTC`, `SPATIAL_GO`, `SPATIAL_NODE`, and `SPATIAL_PYTHON`. Node V8 warms its JIT tiers before timing; Go and NumPy run single-threaded.

- **STR Build + Box Queries:**
  - **Input:** 50,000 clustered + uniform 2D boxes, 2,000 selective range boxes
  - **Timed work:** Bulk-loaded flat SoA STR R-Tree build (fanout 16) + 2,000 exact box overlap queries (sorted ascending by ID)
  - **Checksum:** `37758:1093225663`
- **STR 10-NN:**
  - **Input:** Same 50,000-box STR R-Tree, 2,000 query points
  - **Timed work:** 2,000 exact Hjaltason-Samet best-first priority-queue Euclidean 10-NN queries with `(dist asc, id asc)` tie-breaking
  - **Checksum:** `480487453:2124654907`
- **Polygon Boolean Overlay:**
  - **Input:** 200 overlapping pairs of 64-vertex non-convex gear/star polygons
  - **Timed work:** Exact union, intersection, and difference (`600` boolean overlays total) with ring extraction and area accumulation
  - **Checksum:** `7346:828568303`

All six arms implement the same flat SoA STR R-Tree (fanout 16), best-first binary min-heap Euclidean 10-NN, and planar segment overlay + winding classification + sharpest-left-turn ring extraction pipeline. The five non-Alien reference baselines use fast binary64 orientation without input/output polygon validation, exact rational fallback, snap-rounding, or canonical ring simplification, whereas the Alien arm runs the full validated exact-predicate `spatial` public API (including input and post-output self-intersection validation and canonical ring sorting on every boolean call), making Alien's measured boolean times conservative. These benchmark guards complement the exhaustive exact oracles, review regressions, and 51,200-trial edge suite in `tests/spatial_test.aln`, `tests/spatial_review_test.aln`, and `tests/spatial_edge_test.aln`.

## Reference Results (5 Interleaved Rounds, Pinned Core, 3/3 `#1` Clean Sweep!)

Fresh runner-generated medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 136, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, exact checksum parity across all 6 arms):

- **STR 50k + 2k Box (`#1` overall):** Alien `-O2` **`6.19 ms`** (**1.85x** faster than Rust `11.46 ms`, **1.87x** faster than C `11.60 ms`, **2.17x** faster than Go `13.44 ms`, **4.05x** faster than Node `25.09 ms`, **7.93x** faster than Python `49.09 ms`).
- **STR 2k 10-NN (`#1` overall):** Alien `-O2` **`8.55 ms`** (beats Go `8.88 ms`, C `9.38 ms`, Rust `9.47 ms`, Node `16.04 ms`, Python `87.51 ms`).
- **200x 64-v Bool U+I+D (`#1` overall):** Alien `-O2` **`62.84 ms`** (**1.13x** faster than Rust `71.26 ms`, **1.47x** faster than C `92.23 ms`, **2.00x** faster than Go `125.78 ms`, **2.13x** faster than Node `134.06 ms`, **22.6x** faster than Python `1,419.3 ms`), while running Alien's full validated exact-predicate `spatial` public API.
