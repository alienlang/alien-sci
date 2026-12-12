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

## Reference Results (5 Interleaved Rounds, Pinned Core)

Fresh pinned medians are recorded in `bench/spatial/results.json` (GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, C ASan+UBSan+LSan clean, exact checksum parity across all 6 arms):

- **STR 50k + 2k Box:** Alien `-O2` 12.85 ms (beats Go 13.36 ms, Node 17.17 ms, Python 48.34 ms; C 11.79 ms, Rust 11.61 ms).
- **STR 2k 10-NN:** Alien `-O2` 9.29 ms (beats C 9.35 ms, Rust 9.60 ms, Node 10.02 ms, Python 86.68 ms; Go 8.85 ms).
- **200x 64-v Bool U+I+D:** Alien `-O2` 119.16 ms (beats Go 125.74 ms, Node 133.94 ms, Python 1,428.79 ms; C 92.33 ms, Rust 72.04 ms).

## Open Compiler Optimization Opportunities

- **Small `def-` helper inlining and inter-procedural `pwf`/BCE:** Small private `def-` helpers in `lib/spatial_rtree.aln` and `lib/spatial_bool.aln` (4-ary heap sift, segment-intersection predicate, DCEL face trace) still incur per-call `pwf` writability and bounds checks that compiler-level inter-procedural `pwf` propagation and helper inlining will eliminate.
