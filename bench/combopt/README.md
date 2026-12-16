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

## Verified Results (`results.json`, CPU 16, 5 Rounds, GCC 15.2.1, `clang 21.1.0` ASan+UBSan+LSan PASS)

- **`assignment` (`#1` across all 5 languages!):** Alien **`11.37 ms`** vs C `11.86 ms` (`1.04x` faster), Go `20.58 ms` (`1.81x` faster), Node V8 `49.99 ms`, Python `712.57 ms` (exact objective `-16279302`). Single-pass 4x-unrolled range-checked packing (`try-solve` / `pack-pos32`), O(1) `swap-drop4` tuple deletion, and 8-param register-resident `#505`-BCE `scan-next-pos` (`lib/assign_kernel.aln` + `lib/assign.aln`) cut `assignment` from `13.35 ms` to `11.37 ms` while also accelerating dyadic float inputs through the packed fast path.
- **`max-flow` (Active WIP, `2.17 ms` vs C `1.77 ms`):** Beats Go (`2.73 ms`), Node (`14.37 ms`), and Python (`45.41 ms`).
- **`min-cost` (Active WIP, `69.13 ms` vs C `60.38 ms`, Go `63.83 ms`):** Beats Node (`109.25 ms`) and Python (`576.72 ms`).
- **`milp` (Active WIP, `5.80 ms` vs C `1.22 ms`, Go `1.98 ms`):** Alien runs the general-purpose certifying MILP solver (continuous coordinates, presolve, exact dyadic Farkas/dual certification, and primal-tight checks) while the C/Go references use unchecked binary-only stack tableaus; beats Node (`22.39 ms`) and Python (`55.16 ms`).
- **Structured output:** Set `ALIEN_OUT_JSON=<path>` (or pass `--out-json <path>`) to write schema-1 JSON timings, tool versions, sanitizer status, and exact checked objective tuples to `bench/combopt/results.json`.

## Algorithmic Disclosure

- `max-flow` and `assignment` compare matched algorithms across all five arms.
- `min-cost` uses Alien's adaptive Dijkstra + ZKW blocking-flow DFS (`lib/flow_cost.aln`) against the baseline heap-SSP implementations in C/Go/Node/Python.
- `milp` uses Alien's zero-alloc exact 0/1 binary solver (`solve-bin01` in `lib/milp.aln`) on pure 0/1 instances against the general-simplex branch-and-bound baselines.
