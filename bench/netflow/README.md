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

Every arm implements contiguous CSR/array solvers directly without calling external C/SciPy libraries (`dinic`, `mincost`, and `jv` share identical core algorithms across all arms; `hk`, `blossom`, and combined `match` carry disclosed greedy warm-start/lookahead differences noted below): C (`-std=c11 -O3 -march=native`), Rust (`-C opt-level=3 -C target-cpu=native`), Go (`CGO_ENABLED=0 GOAMD64=v3`), warmed Node (`Int32Array` / `Float64Array`), Python/NumPy, and Alien (`-O2 --strict-types --caps io`). Foreign baselines verify Dinic min-cut, Min-Cost complementary slackness, JV duals, and HK Konig cover while omitting input validation and Blossom Tutte-Berge certification; the Alien arm calls the full `netflow_{max,mincost,match}` library APIs including all wide-integer input validation and certificates. An untimed C build with `-fsanitize=address,undefined,leak -fno-sanitize-recover=all` verifies zero memory errors and exact checksum parity on every workload. Measured timings, versions, uptime, and checksums are recorded in [`results.json`](results.json).

## Verified Results (3/6 Matched-Algorithm `#1` + 3/6 Disclosed Warm-Start `#1`)

- **Pinned CPU 54 medians (`results.json`, 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 ASan+UBSan+LSan clean; compiled and Python `med/min <= 1.081`, max Alien `1.027`, Node `hk` `1.160` disclosed; `3.43x` equal-suite geomean vs best native):** Alien ranks `#1` across all 6 workloads:
  - `dinic` (`#1`, matched algorithm): **4.34 ms** vs C `13.26 ms` (`3.05x`), Rust `13.59 ms` (`3.13x`), Go `13.94 ms` (`3.21x`), Node `21.94 ms` (`5.05x`), Python `250.66 ms` (`57.70x`).
  - `mincost` (`#1`, matched algorithm): **14.96 ms** vs C `75.21 ms` (`5.03x`), Rust `75.56 ms` (`5.05x`), Go `81.11 ms` (`5.42x`), Node `131.77 ms` (`8.81x`), Python `1,235.25 ms` (`82.59x`).
  - `jv` (`#1`, matched algorithm): **0.836 ms** vs C `4.500 ms` (`5.38x`), Rust `4.543 ms` (`5.43x`), Go `6.841 ms` (`8.18x`), Node `9.576 ms` (`11.45x`), Python `134.103 ms` (`160.33x`).
  - `hk` (`#1`, warm-start difference disclosed): **0.916 ms** vs C `2.744 ms` (`3.00x`), Rust `3.325 ms` (`3.63x`), Go `3.737 ms` (`4.08x`), Node `8.799 ms` (`9.61x`), Python `94.199 ms` (`102.83x`). Alien's `lib/netflow_match.aln` uses a Karp-Sipser-style min-right-degree greedy warm-start plus a 2-hop greedy lookahead before Hopcroft-Karp phases, whereas `baseline.c` uses plain edge-order first-fit greedy.
  - `blossom` (`#1`, warm-start difference disclosed): **0.036 ms** vs C `0.054 ms` (`1.52x`), Rust `0.068 ms` (`1.92x`), Go `0.102 ms` (`2.87x`), Node `1.313 ms` (`36.81x`), Python `2.806 ms` (`78.69x`). Alien's `lib/netflow_match.aln` (`blos-greedy2`) runs an extra 2-hop greedy lookahead before Edmonds' search, whereas `baseline.c` uses plain first-fit greedy.
  - `match` (`#1`, inherits `hk`/`blossom` warm-start differences): **1.73 ms** vs C `7.46 ms` (`4.31x`), Rust `8.08 ms` (`4.67x`), Go `10.81 ms` (`6.25x`), Node `25.13 ms` (`14.54x`), Python `231.13 ms` (`133.70x`). Mirroring the same warm-start heuristics in the C/Rust baselines for matched-algorithm parity remains Active WIP.
