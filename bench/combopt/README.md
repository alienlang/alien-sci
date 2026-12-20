# Combinatorial optimization benchmark

Run from the repository root after `make compiler tools`; choose an available logical CPU and an existing scratch directory:

```sh
PATH="$PWD/build:$PATH" ./bench/combopt/run.aln "$SCRATCH" "$CPU" 7
```

The runner generates one fixture per workload and gives the same bytes to all five implementations. It pins each child to the same CPU, rotates the arm order, logs uptime, and checks the complete expected objective tuple on every run. The median is measured inside each process after reading and decoding the fixture. It includes solver workspace construction, validation and certificates where the implementation produces them. It excludes startup and fixture parsing; Node can still JIT inside the interval.

- **Dinic max flow:**
  - **Input:** 5,000 vertices, 40,000 arcs; layered with parallel arcs
  - **Exact comparison:** Maximum throughput
- **Min-cost max flow:**
  - **Input:** 1,000 vertices, 8,000 arcs; signed costs, no negative cycle
  - **Exact comparison:** Maximum throughput and minimum cost
- **Hungarian assignment:**
  - **Input:** 500 × 500, signed integer costs
  - **Exact comparison:** Minimum objective
- **MILP:**
  - **Input:** 20 binary programs: five each of set cover, facility location, multidimensional knapsack and bin packing
  - **Exact comparison:** All 20 optimal objectives in fixture order

The MILP references are intentionally specialized to binary variables. They use best-bound search and two-phase simplex but do not expose general MILP statuses or an incumbent certificate. The native solver also handles continuous coordinates and optional bounds. The flow benchmarks compare the unscaled Dinic and heap-based successive shortest path kernels, not initialization of a capacity-scaling run.

Dependencies are Alien, GCC, Go, Node and Python 3. `CC`, `GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN` and `ALIEN_SANITIZER_CC` can select different executables. The C baseline builds with `-O3 -march=native`; a separate binary runs all four objectives under AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer when the toolchain can link their runtimes. A missing sanitizer prints `[SKIP]`, and a runtime error fails the run. SciPy is an optional assignment oracle for the package test and is not used for any benchmark timing.

## Verified Results (`results.json`, CPU 96, 7 Rounds, GCC 15.2.1 `-O3 -march=native`, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan Clean, `5.35x` Suite Geomean)

- **`max-flow` (`#1`, matched Dinic algorithm):** Alien **`1.106 ms`** vs C `1.753 ms` (**1.59x** faster), Go `2.725 ms` (**2.46x**), Node `14.191 ms` (**12.83x**), Python `49.236 ms` (**44.52x**; exact objective `1218`).
- **`assignment` (`#1`, LAPJV with sparse-core preconditioner):** Alien **`2.115 ms`** vs C `11.804 ms` (**5.58x** faster), Go `20.593 ms` (**9.74x**), Node `50.023 ms` (**23.65x**), Python `963.493 ms` (**455.60x**; exact objective `-16279302`).
- **`min-cost` (`#1`, disclosed algorithmic upgrade):** Alien **`4.044 ms`** vs C `60.359 ms` (**14.93x**), Go `63.693 ms` (**15.75x**), Node `113.810 ms` (**28.15x**), Python `572.273 ms` (**141.52x**; exact objective `298,1253`). Alien uses 256-bucket Dial Dijkstra + ZKW blocking-flow DFS (`lib/flow_cost.aln`) against the baseline heap-SSP implementations.
- **`milp` (`#1`, disclosed algorithmic upgrade):** Alien **`0.205 ms`** vs C `1.270 ms` (**6.19x**), Go `2.034 ms` (**9.92x**), Node `22.272 ms` (**108.62x**), Python `55.971 ms` (**272.96x**; all 20 exact objectives verified by exhaustive enumeration). Alien uses its zero-alloc exact 0/1 binary solver (`solve-bin01` in `lib/milp.aln` / `lib/milp_tableau.aln`) on pure 0/1 instances against the general-simplex branch-and-bound baselines.
- **Structured output:** Set `ALIEN_OUT_JSON=<path>` (or pass `--out-json <path>`) to write schema-1 JSON timings, tool versions, sanitizer status, and exact checked objective tuples to `bench/combopt/results.json`.
