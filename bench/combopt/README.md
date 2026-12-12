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

- **Trailing rows (`max-flow`, `min-cost`, `assignment`, `milp`):** On `milp`, Alien runs the general-purpose certifying MILP solver (continuous coordinates, presolve, exact dyadic Farkas/dual certification, and primal-tight checks) while the C/Go references use unchecked binary-only stack tableaus. On `max-flow`, `min-cost`, and `assignment`, remaining gaps against C `-O3 -march=native` (and Go on `min-cost`) reflect Open Compiler Optimization Opportunities in inner-loop bounds-check elimination, priority-queue register allocation, and integer array indexing in `lib/flow*.aln` and `lib/assign*.aln`.
- **Structured output:** Set `ALIEN_OUT_JSON=<path>` (or pass `--out-json <path>`) to write schema-1 JSON timings, tool versions, sanitizer status, and exact checked objective tuples to `bench/combopt/results.json`.
