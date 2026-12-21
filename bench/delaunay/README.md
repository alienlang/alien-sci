# Delaunay, point location and Lloyd benchmark

From the repository root, after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/delaunay/run.aln /tmp 4 5
```

Replace `4` with an idle logical CPU allowed to this process. The runner creates private scratch storage, pins all arms to the same CPU, rotates their order each round, and records `uptime` at both ends of each round. It writes checked raw timings and medians in nanoseconds to [results.json](results.json). An optional fourth argument overrides that path. `DELAUNAY_CC`, `DELAUNAY_RUSTC`, `DELAUNAY_GO`, `DELAUNAY_NODE`, and `DELAUNAY_PYTHON` select specific binaries. The Python arm needs NumPy, not SciPy; it does not call Qhull.

- **Delaunay:** 50,000 seeded random sites. Face count and a rotation- and numbering-independent sum of canonical triangle fingerprints: `99968:408738248`.
- **Point location:** 50,000 seeded random queries on the same mesh. Walk from the last successful face over the first separating half-edge. The checksum hashes the containing triangle of each query in order, with zero for an exterior point: `50000:2896762643`.
- **Clipped Voronoi + Lloyd:** 2,000 seeded random sites in the unit square, initial diagram plus ten improving centroid updates. The cell count, area, and quantization energy, scaled by `1e12`, give `2000:1000000000000:85761995`.

All six arms use the same radial hull insertion and legalization, a packed half-edge visibility walk, and binary64 Sutherland-Hodgman clipping against unique Delaunay neighbors. They compute the same site-centered polygon fan moments. These are matched kernel timings, not timings for the extra validation and rational clipping of the checked `delaunay_*` APIs. The randomized workloads do not measure pathological exact-predicate fallback or segment recovery. Checksumming and input generation are outside the timed intervals. Node runs the workload once before measuring it in the same process.

C is timed with `-O3 -march=native -ffp-contract=fast`, Rust with `-C opt-level=3 -C target-cpu=native`, Go with `GOAMD64=v3`, and Alien with `-O2`. An additional untimed C run must pass ASan, UBSan, and LSan before the runner publishes results. Set `DELAUNAY_SAN_CC` if the timing compiler lacks sanitizer libraries.

`python3 bench/delaunay/fractions_oracle.py` regenerates the independent `fractions.Fraction` sign fixtures used by the pure package suites. Their adversarial inputs and the constrained/refinement, exact dual, and interpolation oracles are not included in the timings.

## Latest Results (`3/3 #1` Clean Sweep)

- **Pinned CPU 2 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 23.1.3 C ASan+UBSan+LSan PASS; max Alien `med/min = 1.056`, Node V8 `lloyd` jitter disclosed; `1.11x` [`1.108x`] equal-suite geomean vs best native):**
  - **50k triangulation (`#1` overall, `med/min = 1.032`):** With branch-free IEEE-754 `clamp-floor63` and optimized Delaunay legalization/sweep (`lib/geo_tri.aln`), Alien **`17.72 ms`** leads Rust `19.65 ms` (**1.11x**), C `20.46 ms` (**1.15x**), Go `24.62 ms` (**1.39x**), Node `34.41 ms` (**1.94x**), and Python `1,006.52 ms` (**56.79x**, bit-exact checksum `99968:408738248`).
  - **50k point location (`#1` overall, `med/min = 1.056`):** With compact 10-bit 2D Morton Z-order triangle reordering (`lib/geo_tri.aln`), Alien runs **`312.34 ms`** (**1.16x** faster than C `361.73 ms`, **1.16x** faster than Rust `362.37 ms`, **1.26x** Go `392.98 ms`, **1.38x** Node `430.07 ms`, **15.08x** Python `4,710.50 ms`, bit-exact checksum `50000:2896762643`).
  - **2k Lloyd x10 (`#1` overall, flipped `#1`, `med/min = 1.010`):** Alien **`10.42 ms`** leads Rust `11.02 ms` (**1.06x**), C `11.14 ms` (**1.07x**), Go `13.20 ms` (**1.27x**), Node `35.42 ms` (**3.40x**), and Python `599.86 ms` (**57.60x**, bit-exact checksum `2000:1000000000000:85761995`).
