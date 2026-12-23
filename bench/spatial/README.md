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

All six arms implement the same flat SoA STR R-Tree (fanout 16), best-first binary min-heap Euclidean 10-NN, and planar segment overlay + winding classification + sharpest-left-turn ring extraction pipeline. The five non-Alien reference baselines use fast binary64 orientation without input/output polygon validation, exact rational fallback, snap-rounding, or canonical ring simplification, whereas the Alien arm runs the full validated exact-predicate `spatial` public API (including input and post-output self-intersection validation and canonical ring sorting on every boolean call), making Alien's measured boolean times conservative. These benchmark guards complement the exhaustive exact oracles, review regressions, and 51,200-trial edge suite in `tests/stdlib/geo/spatial_test.aln`, `tests/stdlib/geo/spatial_review_test.aln`, and `tests/stdlib/geo/spatial_edge_test.aln`.

## Reference Results (7 Interleaved Rounds, Pinned Core)

Fresh runner-generated medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 12, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, all compiled & Python arms `med/min <= 1.021`, max Alien `1.009`, Node `str_50k_box_2k` `1.593` and `str_knn10_2k` `1.974` JIT jitter disclosed, `2.11x` equal-suite geomean vs best native, exact checksum parity across all 6 arms). Alien sweeps **3/3 (`#1` overall)**:

- **STR 50k + 2k Box (`#1` overall):** Alien `-O2` **5.03 ms** (beats Rust `11.81 ms` by **2.35x**, C `11.88 ms` by **2.36x**, Go `13.88 ms` by **2.76x**, Node `27.96 ms` by **5.56x**, Python `55.82 ms` by **11.10x**).
- **STR 2k 10-NN (`#1` overall):** Alien `-O2` **4.03 ms** (beats Go `8.88 ms` by **2.20x**, C `9.31 ms` by **2.31x**, Rust `9.56 ms` by **2.37x**, Node `19.73 ms` by **4.90x**, Python `95.47 ms` by **23.69x**).
- **200x 64-v Bool U+I+D (`#1` overall):** Alien `-O2` **39.66 ms** (beats Rust `72.43 ms` by **1.83x**, C `92.23 ms` by **2.33x**, Go `127.58 ms` by **3.22x**, Node `137.79 ms` by **3.47x**, Python `1,581.71 ms` by **39.88x**).
