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

## Reference Results (7 Interleaved Rounds, Pinned Core)

Fresh runner-generated medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 32, GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, C ASan+UBSan+LSan clean, exact checksum parity across all 6 arms):

- **STR 50k + 2k Box (Active WIP vs C/Rust):** Alien `-O2` 12.24 ms (within 1.07x of Rust 11.41 ms and 1.06x of C 11.57 ms; beats Go 13.49 ms, Node 27.20 ms, Python 48.43 ms).
- **STR 2k 10-NN:** Alien `-O2` **8.75 ms (`#1` overall across 7 interleaved rounds, 6/7 samples below Go median)** (beats Go 8.84 ms, C 9.31 ms, Rust 9.45 ms, Node 21.35 ms, Python 87.48 ms) via full-4-child lazy-tag `fheap-sift-down` and `fheap-sift-batch` in `lib/spatial_rtree.aln`.
- **200x 64-v Bool U+I+D (Active WIP vs C/Rust):** Alien `-O2` 109.53 ms (down from 119.58 ms via zero-boxing <=5-XMM sweep loops in `lib/spatial_bool.aln` and degree-2 half-edge fast path in `lib/spatial_bool_snap.aln`; beats Go 125.01 ms, Node 134.60 ms, Python 1,423.43 ms; trails Rust 72.45 ms, C 92.26 ms).

## Open Compiler Optimization Opportunities (Active WIP)

- **Small `def-` helper inlining and inter-procedural `pwf`/BCE (Active WIP):** Small private `def-` helpers in `lib/spatial_rtree.aln`, `lib/spatial_bool.aln`, and `lib/spatial_bool_snap.aln` (segment-intersection predicate, DCEL face trace, output ring validation) still incur per-call `pwf` writability and bounds checks that compiler-level inter-procedural `pwf` propagation and helper inlining will eliminate.
