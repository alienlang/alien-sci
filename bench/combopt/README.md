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

## Verified Results (`results.json`, CPU 140, 5 Rounds, GCC 15.2.1 `-O3 -march=native`)

- **`max-flow` (`#1`, matched Dinic algorithm):** Alien **`1.42 ms`** vs C `1.87 ms` (**1.32x** faster), Go `3.05 ms` (**2.15x**), Node `12.65 ms`, Python `66.68 ms` (exact objective `1218`).
- **`assignment` (`#1`, matched Hungarian algorithm):** Alien **`11.49 ms`** vs C `11.86 ms` (**1.03x** faster), Go `20.46 ms` (**1.78x**), Node `44.79 ms`, Python `1,287.26 ms` (exact objective `-16279302`).
- **`min-cost` (`#1`, disclosed algorithmic upgrade):** Alien **`11.42 ms`** vs C `60.42 ms` (**5.29x**), Go `64.46 ms` (**5.64x**), Node `108.71 ms`, Python `729.77 ms` (exact objective `298,1253`). Alien uses adaptive Dijkstra + ZKW blocking-flow DFS (`lib/flow_cost.aln`) against the baseline heap-SSP implementations.
- **`milp` (`#1`, disclosed algorithmic upgrade):** Alien **`0.79 ms`** vs C `1.23 ms` (**1.56x**), Go `1.99 ms` (**2.52x**), Node `21.80 ms`, Python `93.01 ms` (all 20 exact objectives verified by exhaustive enumeration). Alien uses its zero-alloc exact 0/1 binary solver (`solve-bin01` in `lib/milp.aln`) on pure 0/1 instances against the general-simplex branch-and-bound baselines.
- **Structured output:** Set `ALIEN_OUT_JSON=<path>` (or pass `--out-json <path>`) to write schema-1 JSON timings, tool versions, sanitizer status, and exact checked objective tuples to `bench/combopt/results.json`.
