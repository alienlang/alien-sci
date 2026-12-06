# Finite-domain CP benchmark

From the repository root with the Alien tools built:

```sh
PATH="$PWD/build:$PATH" ALIEN_CP_CPU=2 ./bench/cp/run.aln
```

Select an idle logical CPU in the current affinity mask. The runner prints `uptime` before and after collection, pins each command to the same CPU, and rotates language order over seven measured rounds after a warmup. Reported values are median process wall time in microseconds; they include interpreter/process startup and witness checks, but not compilation or sanitizers. It runs Alien `-O2`, C `-O3 -march=native`, Rust `-C opt-level=3 -C target-cpu=native`, Go, Node and Python. It separately requires clean C ASan, UBSan and LSan runs. Set `ALIEN_CP_CC`, `ALIEN_CP_SAN_CC`, `ALIEN_CP_RUSTC`, `ALIEN_CP_GO`, `ALIEN_CP_NODE`, `ALIEN_CP_PYTHON` or `ALIEN_BIN` to select a different toolchain. The Python reference uses `int.bit_count()` (Python 3.10 or newer).

- **200 Sudokus:** [`sudoku.txt`](sudoku.txt) contains 100 distinct row/column/digit isomorphs each of AI Escargot and the 17-clue seed in [`exp_cp_test.aln`](../../tests/exp_cp_test.aln). Both seeds are checked for uniqueness in the exact suite. This is a fixed order-sensitivity corpus, not 200 independently sourced puzzle structures. Each arm checks the givens and all 27 units and hashes every solved digit.
- **Queens:** Find and validate an N=100 placement and enumerate all 2,680 N=11 placements. The N=11 checksum covers every enumerated witness and is independent of order. N=100 is a feasibility check: Alien solves the unconstrained finite-domain model and the references use the even-then-odd construction, so the exact placements are not compared.
- **Job shop:** Optimize the makespan of 200 two-job, two-machine inputs (81 distinct duration vectors, cycled). Alien uses cumulative constraints and branch-and-bound; the references enumerate starts with an independent non-overlap predicate. The checksum covers the exact optimum of every input.

This is an end-to-end comparison of a general modeling and search library with dependency-free specialized reference kernels, not a comparison of the same solver algorithm in six languages. It makes no OR-Tools or Gecode performance claim.
