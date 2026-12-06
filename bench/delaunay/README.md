# Delaunay, Voronoi and quality-mesh benchmark

From the repository root, after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/delaunay/run.aln /tmp 4 5
```

Replace `4` with an idle logical CPU allowed to this process. The runner creates a private scratch directory, pins all arms to that CPU, rotates their order each round, reports `uptime`, and prints median in-process microseconds. `DELAUNAY_CC`, `DELAUNAY_RUSTC`, `DELAUNAY_GO`, `DELAUNAY_NODE`, and `DELAUNAY_PYTHON` can select specific binaries. The Python reference needs NumPy and SciPy. The C reference is built with `-O3 -march=native`; an additional untimed C run checks ASan, UBSan, and LSan. Set `DELAUNAY_SAN_CC` if the timing compiler lacks sanitizer libraries.

| Workload | Input and checked output |
|---|---|
| Delaunay | 20,000 seeded random points. Both triangle count and the sum of triangle areas are checked: `39973:998763206` with area scaled by `1e9`. |
| Clipped Voronoi + Lloyd | 2,000 seeded random sites in the unit square, with the initial diagram plus five centroid updates. Cell count, area and quantization energy are checked: `2000:1000000000000:89304236`, with area and energy scaled by `1e12`. |
| Two-hole plate | Slotted, conforming quarter-grid plate with two holes and 12 deliberately omitted interior sites. All arms insert computed circumcenters. The refined triangle count, area and retained boundary edges are checked: `2688:84000000000:240`, with area scaled by `1e9`. |

The Alien arm includes exact predicates, certification, rational half-plane clipping, and the general constrained mesher. C, Rust, Go and Node reuse the older geometry benchmark's radial sweep; Python uses SciPy Qhull. The reference arms use binary64 clipping, not exact rational clipping, and verify the plate's existing conforming barriers rather than implement arbitrary segment recovery. The unseeded, 18-to-2,937-triangle plate in the package suite exercises the general mesher separately.

To regenerate the exact predicate fixtures independently, run `python3 bench/delaunay/fractions_oracle.py`. It evaluates the original IEEE-754 inputs as Python `fractions.Fraction` values and prints the pinned sign pairs used by the pure suite.
