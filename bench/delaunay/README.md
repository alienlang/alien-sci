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

## Latest Results & Open Compiler Optimization Opportunities

- **Pinned CPU 152 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS; all compiled & NumPy arms `med/min <= 1.032`, max Alien `1.032`; Node V8 `lloyd` `2.047` disclosed; `1.06x` [`1.057x`] equal-suite geomean vs best native):**
  - **50k point location (`#1` overall, `med/min = 1.011`):** With compact 10-bit 2D Morton Z-order triangle reordering (`lib/geo_tri.aln`), Alien runs **`281.53 ms`** (**1.27x** faster than Rust `358.75 ms`, **1.31x** faster than C `369.04 ms`, **1.53x** Go `430.70 ms`, **1.56x** Node `440.31 ms`, **17.53x** Python `4,936.07 ms`, bit-exact checksum `50000:2896762643`).
  - **50k triangulation (`#1` overall, `med/min = 1.032`):** Alien **`20.90 ms`** leads Rust `21.76 ms` (**1.04x**), C `23.14 ms` (**1.11x**), Go `27.71 ms` (**1.33x**), Node `35.65 ms` (**1.71x**), and Python `1,249.49 ms` (**59.78x**).
  - **2k Lloyd x10 (`Active WIP` vs C/Rust):** Alien `14.04 ms` beats Go `14.91 ms` (**1.06x**), Node `39.07 ms` (**2.78x**), and Python `754.74 ms` (**53.76x**), trailing Rust `12.51 ms` (`+12.3%`) and C `12.51 ms` (`+12.2%`).
- **Open compiler optimization opportunity:** On `lloyd_2000_x10`, multi-branch writable-BCE hoisting in `clip-cell` remains an active compiler opportunity (`Active WIP`).
