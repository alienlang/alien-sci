# Exact Network Flows, Minimum-Cost Flows, and General Matching Benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU=10 ./bench/netflow/run.aln --out-json bench/netflow/results.json
```

Choose a quiet logical CPU with `ALIEN_BENCH_CPU`. The runner rotates arm order across three timed rounds by default (`ALIEN_BENCH_ROUNDS` overrides it), records `uptime` before and after, and reports the median per-solve duration in milliseconds. Input graph and matrix construction, process startup, and warmup solves run outside the timed loop. Set `ALIEN_PYTHON_BIN` to Python 3.9+ with NumPy, `ALIEN_NODE_BIN` to Node, `ALIEN_CC` to a C11 compiler, and `ALIEN_SANITIZER_CC` when a separate compiler provides ASan, UBSan, and LSan runtimes. The runner fails closed on any missing arm, checksum mismatch, or sanitizer diagnostic.

- `dinic`: Dinic maximum flow with contiguous CSR, current-arc pointers, retreat-to-first-saturated-edge, and min-cut + conservation verification on 10,000 nodes and 80,000 directed edges (`10309`).
- `mincost`: Successive shortest augmenting path min-cost max-flow with multi-source SPFA initialization, indexed binary-heap Dijkstra Johnson potentials, and complementary-slackness + conservation verification on 1,000 nodes and 8,000 directed edges with negative edge costs (`358000065161`).
- `jv`: Crouse / Jonker-Volgenant shortest-augmenting-path linear sum assignment with full dual feasibility and zero-gap verification on a 400 x 400 integer matrix (`-1985185`).
- `hk`: Hopcroft-Karp bipartite matching with greedy warm-start, iterative current-arc DFS, and Konig minimum vertex cover verification on an 8,000 x 8,000 bipartite graph with 64,000 edges (`7997`).
- `blossom`: Edmonds' Blossom general non-bipartite matching with greedy warm-start and sparse touched-vertex reset on a 300-node, 900-edge graph with planted odd cycles (`150`).
- `match`: Combined matching suite (`jv` + `hk` + `blossom`, `-1985185:7997:150`).

Every arm implements the same contiguous CSR/array core algorithm directly without calling external C/SciPy solvers: C (`-std=c11 -O3 -march=native`), Rust (`-C opt-level=3 -C target-cpu=native`), Go (`CGO_ENABLED=0 GOAMD64=v3`), warmed Node (`Int32Array` / `Float64Array`), Python/NumPy, and Alien (`-O2 --strict-types --caps io`). Foreign baselines verify Dinic min-cut, Min-Cost complementary slackness, JV duals, and HK Konig cover while omitting input validation and Blossom Tutte-Berge certification; the Alien arm calls the full `netflow_{max,mincost,match}` library APIs including all wide-integer input validation and certificates. An untimed C build with `-fsanitize=address,undefined,leak -fno-sanitize-recover=all` verifies zero memory errors and exact checksum parity on every workload. Measured timings, versions, uptime, and checksums are recorded in [`results.json`](results.json).

## Open Compiler Optimization Opportunities (Active WIP)

- Alien ranks #1 on `mincost` (`45.56 ms` vs C `74.87 ms`, 1.64x faster) and `jv` (`3.32 ms` vs C `4.46 ms`, 1.34x faster), and ties C on `match` (`7.32 ms` vs C `7.31 ms` / Rust `8.02 ms`).
- On `dinic` (`17.74 ms` vs C `13.03 ms`), `hk` (`3.86 ms` vs C `2.71 ms`), and `blossom` (`0.16 ms` vs C `0.05 ms`), disassembly shows 10-11 parameter tail-recursive BFS/DFS loops (`dinic-bfs-u1`, `dinic-dfs-u1`, `hk-bfs`, `hk-scan`) spilling 4-5 arguments to stack slots and emitting per-store `i32` range/writability checks (`rt_err_i32_rng`, `rt_fbip_i32_vec_set`) inside `blos-scan-arcs`, plus Alien's full input validation and Tutte-Berge certificate pass. Eliminating `i32` range checks and loop-invariant stack spills on >6-arg self-tail loops is Active WIP.
