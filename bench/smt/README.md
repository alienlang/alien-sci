# SMT: six-language exact-decision comparison

Run from the repository root after building the compiler and tools:

```sh
PATH="$PWD/build:$PATH" ALIEN_SMT_CPU=0 ./bench/smt/run.aln
```

Choose an idle logical CPU in your affinity mask in place of `0`. The runner uses `taskset`, `timeout`, `uptime`, and `sha256sum`. Tool overrides are `ALIEN_BIN`, `ALIEN_SMT_CC`, `ALIEN_SMT_SAN_CC`, `ALIEN_SMT_RUSTC`, `ALIEN_SMT_GO`, `ALIEN_SMT_NODE`, and `ALIEN_SMT_PYTHON`. Each arm is warmed once, then run in seven rotated rounds. Times are median process wall clock, including startup, input generation, and solving. The runner verifies every sample's exact SAT count and ordered decision checksum. It also runs all three C workloads under ASan, UBSan, and LSan outside timing.

- **`euf`:**
  - **Corpus:** 50 instances, 400 terms each
  - **SAT:** 25
  - **Ordered FNV-1a:** 372840794
- **`lra`:**
  - **Corpus:** 100 instances, 12 variables and 24 rows each
  - **SAT:** 50
  - **Ordered FNV-1a:** 2584034861
- **`combined`:**
  - **Corpus:** 40 disjunctive scheduling instances
  - **SAT:** 31
  - **Ordered FNV-1a:** 1218699280

## Shared workloads and reference algorithms

- **EUF**: Four anchor constants followed by 66 layers of four fresh constants and two ternary applications. Each layer supplies a diamond of equality edges and carries the two applications from the preceding layer as arguments. The third argument is the same anchor for every application. Odd cases omit both edges to the final fourth constant. The last two applications are constrained to be different. References check congruence by pairwise rescanning; Alien uses a hash-consed DAG and also extracts and minimizes a proof on each conflict.
- **LRA**: A fixed 32-bit LCG generates sparse difference constraints `x_v - x_u <= w` or `< w`. An integer potential makes the random prefix feasible. Odd cases end with `x1 <= x0` and `x0 < x1`. Alien runs general exact simplex. References solve the same difference constraints by Bellman-Ford with exact scaled weights: `65536*w - 1` for a strict row, `65536*w` for a weak row. A simple cycle has at most 12 edges, so the scale preserves the sign of every integer weight sum and detects strict zero-sum cycles.
- **Combined**: Each of two Boolean choices selects one of two exact start times. The schedule rules out choosing both primary slots, and constrains `x + gap <= y` and `resource(x) != resource(y)`. Functions have no other constraints, so the resource disequality is possible exactly when `x != y`. The reference programs enumerate the three allowed slot selections. The Alien arm constructs, parses, solves, and certifies the general SMT-LIB formula.

Reference arms are intentionally specialized independent oracles for these workloads, not alternate implementations of the general solver. Their timings are not estimates of how C, Rust, Go, Node, or Python would run the same DPLL(T) algorithm.

- **Verified Results & Open Compiler Optimization Opportunities (`euf`, `lra`, `combined` Active WIP):** Latest CPU 152 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan clean on 3/3 workloads; all Alien, C, Go, and Python arms `med/min <= 1.141`, max Alien `1.050`; Rust `lra` `1.167` and Node `euf` `1.313`, disclosed) include process startup (`0.97x` suite geomean vs best native / `1.00x` vs Rust / `1.14x` vs Go). On `euf` (`5.26 ms`, beating Rust `5.36 ms` [`1.02x`], Go `6.64 ms` [`1.26x`], Node `123.29 ms`, Python `135.27 ms`; within `+0.9%` near-tie of C `5.22 ms`), Alien extracts and minimizes a subset-minimal conflict proof on all 25 UNSAT instances and hash-conses 400 terms per instance while references only return SAT/UNSAT without proof extraction. On `combined` (`4.18 ms`, beating C `4.20 ms` [`1.01x`], Go `4.45 ms` [`1.07x`], Python `16.99 ms`, Node `39.26 ms`; within `+0.1%` near-tie of Rust `4.17 ms`), Alien parses, solves, and certifies full SMT-LIB formulas with deterministic CDCL SAT + DRUP UNSAT proof checking (pinned to exact oracle SHA-256) while references evaluate three hardcoded slot assignments. On `lra` (`4.32 ms`, beating Go `4.81 ms` [`1.11x`], Python `19.42 ms`, Node `44.82 ms`; trailing C `4.00 ms` [`+8.0%`] and Rust `4.24 ms` [`+1.8%`]), Alien runs general exact rational simplex while references run specialized Bellman-Ford. Reducing ELF startup time, persistent HAMT constant-interning overhead in `smt_euf`, and per-query CDCL arena allocation in `sat` remain Active WIP.
- **Structured output:** Pass `--out-json <path>` or set `ALIEN_OUT_JSON=<path>` to write schema-1 JSON timings, tool versions, sanitizer status, and exact SHA-256 transcripts to `bench/smt/results.json`.
