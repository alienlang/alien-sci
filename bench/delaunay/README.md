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

- **Pinned CPU 0 medians ([`results.json`](results.json), 5 rounds, 100% matched algorithm across all 6 arms, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS):**
  - **50k triangulation (Active WIP):** Alien `26.53 ms` (beats Go `31.48 ms`, Node `40.87 ms`, Python `1449.5 ms`; within 3.5% of Rust `25.64 ms` and C `25.66 ms`).
  - **50k point location (Active WIP):** Alien `490.42 ms` (beats Go `548.60 ms`, Node `640.71 ms`, Python `13,403 ms`; within 2.7% of C `477.34 ms` and 4.2% of Rust `470.83 ms`, bit-exact checksum `50000:2896762643`).
  - **2k Lloyd x10 (Active WIP):** Eliminating `(values f64 f64 f64 f64)` boxing in `fan-into!` puts Alien at `18.06 ms` vs C `13.51 ms`, Rust `14.47 ms`, Go `16.90 ms`, Node `44.89 ms`, Python `873.1 ms`.
- **Disassembly & `perf` breakdown:** On `locate`, the matched visibility walk spends ~91% inside `walk` (per-step `3 * floor(k/3)` + separating half-edge orientation tests). On `lloyd_2000_x10`, `perf` shows 39% in `geo_tri` triangulation (`legalize` 22.7%, `insert-point` 4.9%, `find-visible` 4.4%, `walk-forward`/`backward` 5.1%), 27.0% in `clip-cell` (4-arm `!f64-vec` write-barrier/PWF split), and 5.3% in kernel page faults (`clear_page_erms` + `__alloc_frozen_pages`). Unboxed multi-value returns and multi-branch writable-BCE hoisting remain active compiler opportunities.
