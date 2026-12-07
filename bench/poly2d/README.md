# Planar polygon benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/poly2d/run.aln 0 5
```

Replace `0` with a quiet allowed logical CPU. The runner pins every arm to that CPU, rotates the order between rounds, records `uptime`, and writes [`results.json`](results.json) only after all checksums agree and the C baseline passes Clang C11 ASan, UBSan, and LSan. `POLY2D_CC`, `POLY2D_SAN_CC`, `POLY2D_RUSTC`, `POLY2D_GO`, `POLY2D_NODE`, and `POLY2D_PYTHON` override the tool executables. An optional third argument changes the results path.

1. **Overlay:** union, intersection, and difference for 50 pairs of overlapping 64-vertex gears. The checksum weights their exact twice-areas by 1, 17, and 31.
2. **Triangulation:** 200 polygons, each with a 112-vertex outer gear and four four-vertex holes. The checksum is exact twice-area plus 251 times the positive triangle count.
3. **Buffer and box:** alternating unit miter inflation and erosion on 200 64-vertex gears, followed by the minimum oriented box of the result. The checksum is exact twice-area plus 101 times exact box area rounded to thousandths.

The rectilinear fixtures are intentional: the same x-interval splitting and winding classification, angular ring linking, vertical trapezoids, strip-and-wedge buffers, and monotone hull/calipers run without approximating intersections or independently choosing a different polygon engine. The reference arms specialize the formulas to this lattice. C, Rust, and Go use signed 64-bit coordinates; all JavaScript arithmetic stays in the exact integer range of `Number`, and Python uses its native integers. Alien calls the public strict modules, including validation and general rational arithmetic. This is a lattice comparison, not a comparison of arbitrary-precision implementations or a Clipper/GEOS performance proxy.

Timings are in-process and include fixture construction and checksumming. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `opt-level=3` and `target-cpu=native`, Go uses `GOAMD64=v3`, and Node warms the full timed path before reporting. The results file holds both raw nanosecond samples and their per-workload medians.
