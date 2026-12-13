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

- **Pinned CPU 129 medians ([`results.json`](results.json), 5 rounds, 100% matched entry-edge-skip visibility walk across all 6 arms, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS):**
  - **50k point location (`Active WIP` vs C/Rust):** With all six arms running the identical entry-edge-skip visibility walk (reusing the crossed half-edge's translated endpoints and testing only the two non-entry edges in exact `0, 1, 2` slot order), Alien runs **`401.17 ms`** (best `381.38 ms`; beats Go `431.31 ms`, Node `442.28 ms`, Python `5,085 ms`; within `1.07x` of C `373.29 ms` and `1.11x` of Rust `360.55 ms`, bit-exact checksum `50000:2896762643`).
  - **50k triangulation (`Active WIP` vs C/Rust):** Alien `23.85 ms` beats Go `27.67 ms`, Node `36.37 ms`, and Python `1,270 ms`; within `1.04x` of C `22.89 ms` and `1.06x` of Rust `22.58 ms`.
  - **2k Lloyd x10 (`Active WIP` vs C/Rust/Go):** Alien `16.41 ms` beats Node `36.81 ms` and Python `764.1 ms`, trailing C `12.44 ms`, Rust `12.93 ms`, and Go `15.04 ms`.
- **Disassembly & `perf` breakdown:** On `locate`, closing the remaining ~6-11% gap to matched Rust/C requires 128-bit paired `(px, py)` `vmovupd` + `vsubpd` lowering (`Active WIP`). On `lloyd_2000_x10`, multi-branch writable-BCE hoisting in `clip-cell` remains an active compiler opportunity (`Active WIP`).
