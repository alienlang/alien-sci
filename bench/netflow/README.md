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

- **Pinned CPU 161 medians (`results.json`, 5 rounds, `med/min <= 1.15`, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 ASan+UBSan+LSan clean):** Alien ranks `#1` across all 6 workloads:
  - `dinic` (`#1`, matched algorithm): **11.02 ms** vs C `13.51 ms` (`1.23x`), Rust `13.88 ms`, Go `14.25 ms`, Node `22.33 ms`, Python `276.38 ms`.
  - `mincost` (`#1`, matched algorithm): **47.34 ms** vs C `75.43 ms` (`1.59x`), Rust `76.40 ms`, Go `81.53 ms`, Node `131.62 ms`, Python `1242.60 ms`.
  - `jv` (`#1`, matched algorithm): **3.41 ms** vs Rust `4.25 ms` (`1.25x`), C `4.58 ms` (`1.35x`), Go `6.92 ms`, Node `9.53 ms`, Python `134.23 ms`.
  - `hk` (`#1`, warm-start difference disclosed): **1.46 ms** vs C `2.77 ms` (`1.89x`), Rust `3.53 ms` (`2.41x`), Go `3.80 ms`, Node `7.84 ms`, Python `98.52 ms`. Alien's `lib/netflow_match.aln` uses a Karp-Sipser-style min-right-degree greedy warm-start plus a 2-hop greedy lookahead before Hopcroft-Karp phases, whereas `baseline.c` uses plain edge-order first-fit greedy.
  - `blossom` (`#1`, warm-start difference disclosed): **0.041 ms** vs C `0.055 ms` (`1.34x`), Rust `0.080 ms`, Go `0.105 ms`, Node `1.256 ms`, Python `2.775 ms`. Alien's `lib/netflow_match.aln` (`blos-greedy2`) runs an extra 2-hop greedy lookahead before Edmonds' search, whereas `baseline.c` uses plain first-fit greedy.
  - `match` (`#1`, inherits `hk`/`blossom` warm-start differences): **4.74 ms** vs C `7.37 ms` (`1.55x`), Rust `7.82 ms`, Go `10.83 ms`, Node `29.39 ms`, Python `232.83 ms`. Mirroring the same warm-start heuristics in the C/Rust baselines for matched-algorithm parity remains Active WIP.
