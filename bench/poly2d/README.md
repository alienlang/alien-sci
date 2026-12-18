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

## Verified Results (`results.json`, CPU 130, 7 Rounds, 3/3 `#1`)

Pinned logical CPU `130`, 7 interleaved rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=fast`, Clang 21.1.0 C11 ASan+UBSan+LSan clean, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 (all 18 arms `med/min <= 1.083`, max Alien `1.022`):

- **`overlay` (`#1` overall, `med/min = 1.022`):** Alien **`5.67 ms`** vs C `7.45 ms` (**1.31x**), Rust `9.14 ms` (**1.61x**), Go `21.37 ms` (**3.77x**), Node `35.38 ms` (**6.23x**), Python `309.62 ms` (**54.6x**).
- **`tri` (`#1` overall, `med/min = 1.007`):** Alien **`6.41 ms`** vs C `13.06 ms` (**2.04x**), Rust `16.99 ms` (**2.65x**), Go `31.49 ms` (**4.92x**), Node `81.31 ms` (**12.69x**), Python `527.43 ms` (**82.3x**).
- **`offset_obb` (`#1` overall, `med/min = 1.017`):** Alien **`22.90 ms`** vs C `67.82 ms` (**2.96x**), Rust `74.34 ms` (**3.25x**), Go `183.26 ms` (**8.00x**), Node `446.23 ms` (**19.49x**), Python `3,517.61 ms` (**153.6x**).
