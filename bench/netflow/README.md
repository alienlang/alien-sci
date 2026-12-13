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

## Verified Results & Open Compiler Optimization Opportunities (Active WIP)

- **Pinned CPU 151 medians (`results.json`, 5 rounds, GCC 15.2.1, Clang 21.1.0 ASan+UBSan+LSan clean):** Alien sweeps **5/6 `#1`** across all six languages:
  - `dinic`: **12.30 ms (`#1`)** vs C `13.28 ms` (`1.08x`), Rust `13.54 ms`, Go `14.06 ms`, Node `22.58 ms`, Python `248.88 ms`.
  - `mincost`: **47.88 ms (`#1`)** vs C `75.24 ms` (`1.57x`), Rust `76.14 ms`, Go `81.76 ms`, Node `130.80 ms`, Python `1232.90 ms`.
  - `jv`: **3.27 ms (`#1`)** vs Rust `4.23 ms` (`1.30x`), C `4.50 ms` (`1.38x`), Go `6.85 ms`, Node `9.57 ms`, Python `132.79 ms`.
  - `blossom`: **0.040 ms (`#1`)** vs C `0.054 ms` (`1.37x`), Rust `0.076 ms`, Go `0.102 ms`, Node `1.092 ms` (`med/min = 1.183`), Python `2.735 ms`.
  - `match`: **6.11 ms (`#1`)** vs C `7.43 ms` (`1.22x`), Rust `7.85 ms`, Go `10.80 ms`, Node `24.70 ms`, Python `238.33 ms`.
- **`hk` (Active WIP, `2.90 ms` vs C `2.79 ms` = `1.04x`; beats Rust `3.46 ms`, Go `3.72 ms`, Node `7.82 ms`, Python `96.32 ms`):** Closing the remaining `0.11 ms` gap to C for a 6/6 clean sweep is Active WIP (eliminating remaining `i32` range checks and loop-invariant spills in the BFS/DFS loops).
