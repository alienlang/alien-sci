# bench/sat: Certified SAT, weighted MaxSAT and exact cover

This suite measures the pure zero-capability CDCL engine of [`exp.sat`](../../lib/exp/README.md#expsat-sataln)
against implementations of **the same search** in C, Rust, Go, Node.js and Python. Every entrant makes the same
decisions in the same order, so conflict, decision, propagation, restart, reduction and deletion counts agree
exactly on every instance, and the timings compare implementations of one algorithm rather than different
heuristics. Instances come from the deterministic generators of [`exp.sat_gen`](../../lib/exp/sat_gen.aln), so the
repository holds no CNF fixtures.

| File | Role |
| --- | --- |
| [`run.aln`](run.aln) | Benchmark runner: builds the entrants, certifies every answer, then times interleaved pinned rounds |
| [`differential.aln`](differential.aln) | Soundness driver: compiler configurations, the C comparator, the legacy API and a baseline revision |
| [`sat_alien.aln`](sat_alien.aln) | Alien entrant (`exp.sat/sat-solve-flat`); `check` self-certifies, `drat PROOF` checks another solver's proof |
| [`sat_legacy.aln`](sat_legacy.aln) | Legacy-API entrant (`sat-solve-opts`), buildable against older revisions of `lib/exp/sat.aln` |
| [`diff_cases.aln`](diff_cases.aln), [`diff_legacy.aln`](diff_legacy.aln) | Per-configuration case runners of the differential |
| [`fuzz.aln`](fuzz.aln) | Hostile DIMACS/DRAT fuzzer |
| [`cdcl.c`](cdcl.c), [`cdcl.rs`](cdcl.rs), [`cdcl.go`](cdcl.go), [`cdcl.js`](cdcl.js), [`cdcl.py`](cdcl.py) | CDCL comparators implementing the specification below |
| [`dlx.c`](dlx.c), [`dlx.rs`](dlx.rs), [`dlx.go`](dlx.go), [`dlx.js`](dlx.js), [`dlx.py`](dlx.py) | Algorithm X comparators using the same packed links and column order |
| [`dlx_alien.aln`](dlx_alien.aln) | Alien exact-cover entrant and shared fixture generator |
| [`maxsat_alien.aln`](maxsat_alien.aln) | Alien weighted solver entrant with an exhaustive, untimed oracle |
| [`results.json`](results.json) | Recorded times, exact transcript hashes, sanitizer checks, and run metadata |

## Running

The curated regression corpus is 40 seeded 120-variable/510-clause 3-SAT instances and `PHP(7,6)`.
`--combinatorial` also checks the full 12-Queens count and 50 symmetry/digit variants of AI Escargot across
six DLX arms, and the Alien weighted MaxSAT solver against independent exhaustive optima on 15 weighted
Max-3SAT and 15 weighted Max-Cut inputs. MaxSAT currently has an Alien timing only; the truth-table oracle
is not a comparative timing arm. Exact-cover setup and search are timed, not fixture generation or parsing.

```sh
./bench/sat/run.aln --phase120 --combinatorial --reps 3 --pin 9 --cc clang \
  --out-json bench/sat/results.json
```

The combined run checks C under ASan, UBSan and LSan before publishing results. Release arms use `-O3
-march=native` for C, native `opt-level=3` for Rust, `GOAMD64=v3` for Go, and in-process warmup for Node.js.
`--node` and `--python` accept interpreter paths. The result file records the Python version (without local
build suffixes) and uptime before and after the run.

### Recorded results

From [`results.json`](results.json), in milliseconds. CDCL sums the per-instance medians for 41 cases;
DLX reports the median batch time for one 12-Queens count and 50 Sudoku counts.

| Entrant | CDCL (ms) | DLX (ms) |
| --- | ---: | ---: |
| Alien | 173.50 | 187.86 |
| C `-O3` | 98.99 | 96.97 |
| Rust | 114.42 | 109.41 |
| Go | 129.82 | 98.74 |
| Node.js | 258.74 | 342.62 |
| Python | 2,382.86 | 7,613.06 |

All six entrants matched the CDCL and DLX answer transcripts. The Alien-only weighted MaxSAT batch took
58.21 ms and matched all 30 exhaustive optima.

```sh
# Full suite: 3 timed rounds, pinned to CPU 9, with the legacy engine at a baseline revision as "before".
./bench/sat/run.aln --reps 3 --pin 9 --baseline-rev <rev>

# Quick suite (11 small instances, about a minute), or a subset by name.
./bench/sat/run.aln --quick --reps 1
./bench/sat/run.aln --only rand3 --no-python

# Soundness: 13 edge cases + 1,000 generated instances, sanitized C comparator, baseline agreement, fuzzing.
./bench/sat/differential.aln --count 1000 --sanitize --cc clang --baseline-rev <rev> --fuzz 60000
```

Both scripts need `build/alien` (or `--compiler`), GNU time at `/usr/bin/time` (CPU and peak RSS) and `gcc` (or
`--cc`) for the C comparator, which is also the certified reference. Rust, Go, Node.js, Python, `taskset` and
`qemu-aarch64` are optional and print `[SKIP]` lines when absent.

**Certification before timing.** For every instance the runner solves with the C comparator and certifies its
answer independently: a SAT model is re-evaluated against every clause, an UNSAT answer's DRAT proof is replayed
by the RUP checker of `exp.sat` (`sat_alien drat`). Every other entrant must then report the same status and
identical search counters, and each reported model is re-checked; the Alien entrant also certifies its own answer
in process (`sat_alien check`: the model re-evaluated, its proof log replayed). Only then do the timed rounds run,
interleaved (the entrant order rotates every round) and pinned with `taskset`, with `/proc/loadavg` printed before
and after. Python and the baseline run once (their certification run is their sample).

**Metrics.** `solve` is each entrant's own clock around normalization, setup and search (`solve_ns`), excluding
process start and parsing (`parse_ns`); `wall` is the whole process; `CPU` is user plus system time and `RSS` the
peak resident set from GNU time; `ALLOC` is the Alien runtime's `ALLOC_BYTES` (`ALIEN_GC_STATS=1`); propagations
per second and conflicts per second divide the shared counters by the solve time.

## The search specification

Every implementation follows these rules exactly; a deviation shows up as a counter mismatch in the runner and
the differential.

**Literals and input.** Variable `v` has literals `2v` (positive) and `2v + 1` (negative). Clauses are read in
input order; repeated literals are dropped in input order, tautologies are discarded, an empty clause refutes the
formula, and a unit clause is assigned at level 0 when it is read (a false unit marks the formula contradictory).
Two-literal clauses go to binary implication lists: `(a b)` appends `b` to the list of `~a` and `a` to the list of
`~b`. Longer clauses go to the clause arena and are watched on their first two literals: `(cref, c1)` is appended to
the watch list of `~c0` and `(cref, c0)` to that of `~c1`. Variables that occur in some kept clause are inserted
into the decision heap in increasing order; the others are never decided and are false in models.

**Propagation.** The trail is processed in order; each dequeued literal `p` counts as one propagation. Its binary
list is scanned first: a true implied literal is skipped, a false one is a binary conflict, and an unassigned one is
assigned with the binary reason. Then its watch list is scanned with swap removal: a true blocker skips the entry;
otherwise the clause's other watched literal is `c0 ^ c1 ^ false_lit`, and if it is true and not the blocker it
becomes the blocker. Otherwise the literals from position 2 on are scanned for the first non-false one; if found it
takes the false literal's watch position, the false literal moves to its slot, `(cref, other)` is appended to the
watch list of its complement, and the entry is replaced by the list's last entry (the scan does not advance). If
none is found the blocker becomes `other`, which is then a conflict when false or assigned with the clause as its
reason when unassigned.

**Activity.** Integer EVSIDS: activities start at 0 and the increment at 4096. A bump adds the increment and sifts
the variable up the max-heap (strictly greater activity moves up, so ties keep their heap order). After every
conflict the increment grows by `inc / 19` (integer division); when it exceeds 2^26 every activity and the
increment are shifted right by 14. A pop takes the root and sifts the last element down from the root (the larger
child is taken only when strictly greater). Backtracking saves each unassigned variable's phase (the sign of its
last value) and reinserts it when absent from the heap, in trail order from the top. The initial phase is
negative, and a decision pops until it finds an unassigned variable.

**Analysis.** First-UIP learning in MiniSat's order: the conflict clause's literals (or the binary pair) are
visited in clause order, and each resolved literal's reason in arena order skipping the literal's own variable. A
visited variable above level 0 is bumped and marked; current-level variables are counted, others join the learnt
clause. Recursive minimization uses 32-bit abstract levels (`1 << (level & 31)`) and an explicit stack; then the
deepest remaining literal is swapped to position 1 and the clause's LBD counts its distinct levels.

**Learning and restarts.** After backjumping, a unit is asserted at level 0, a binary learnt clause goes to the
binary lists and asserts its first literal with the binary reason, and a longer one is stored with its LBD and
watched on its first two literals before asserting. Restarts follow Luby(100) with MiniSat's base-2 sequence and are
checked when propagation finds no conflict, before reduction and decisions.

**Clause database reduction.** Reduction runs when propagation finds no conflict and the conflict count has reached
the next reduction point (first 2,000; the gap grows by 300 each time and the next point is the current count plus
the gap). Candidates are learnt clauses with LBD above 2 that are not the reason of one of their watched literals.
They are counted in 64 LBD buckets (LBD capped at 63); half of them are deleted, highest LBD first and oldest first
within the cut bucket. Watch lists are filtered in order, reasons are forwarded, and the arena is compacted in place.

**Budgets.** A conflict found once the conflict budget has been counted ends the search as `max-conflicts` without
being counted (so contradictory input units need a budget of one, and an empty input clause needs none); a decision
is refused once the decision budget is reached (`max-decisions`); and the Alien engine also checks its propagation
budget when propagation ends without conflict (`work-limit`).

**Comparator I/O.** `cdcl FILE.cnf [PROOF.drat | -] [MAX_CONFLICTS] [MAX_DECISIONS]` (the Go, Node.js and Python
comparators take `FILE.cnf [PROOF.drat]`) prints `s SATISFIABLE`, `s UNSATISFIABLE` or `s UNKNOWN`, a `c stats`
line with the counters and `parse_ns`/`solve_ns`, and for SAT one `v ... 0` model line.

## Results

`./bench/sat/run.aln --reps 5 --pin 136 --baseline-rev origin/main` on a shared 192-vCPU AMD EPYC Genoa server
(load average 206 to 219 during the run), gcc 11.5 `-O3`, Go 1.27, Node.js 24.19, CPython 3.9, Alien `-O2`. Times
are median solve milliseconds over 5 interleaved rounds (Python: one run, 120 s timeout). `Alien origin/main` is
the previous engine through the legacy API: `unknown` means it stopped at its conflict, decision or work limits.

| Instance | Result | Conflicts | Propagations | C -O3 | Go | Node.js | Python | Alien origin/main | Alien | Alien/C |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| rand3-n200-m852-s1 | UNSAT | 16,239 | 623,080 | 152.3 | 196.3 | 471.1 | 6,052.8 | unknown | 338.6 | 2.22x |
| rand3-n200-m852-s2 | SAT | 6,733 | 262,232 | 58.4 | 81.2 | 210.3 | 2,246.6 | 95.0 | 121.9 | 2.09x |
| rand3-n225-m959-s2 | UNSAT | 22,133 | 928,205 | 230.9 | 303.5 | 560.1 | 9,805.5 | unknown | 498.3 | 2.16x |
| rand3-n225-m959-s3 | SAT | 12,044 | 500,743 | 123.9 | 163.8 | 328.6 | 4,898.2 | 120.0 | 268.8 | 2.17x |
| rand3-n250-m1065-s3 | UNSAT | 47,474 | 2,099,657 | 628.8 | 810.5 | 1,296.0 | 27,197.1 | unknown | 1,341.6 | 2.13x |
| rand3-n250-m1065-s4 | SAT | 73,901 | 3,180,813 | 1,093.0 | 1,439.6 | 1,871.0 | 51,407.5 | unknown | 2,351.9 | 2.15x |
| php-7 | UNSAT | 3,844 | 48,424 | 41.2 | 57.3 | 164.9 | 1,600.8 | unknown | 100.7 | 2.44x |
| php-8 | UNSAT | 23,032 | 296,256 | 382.8 | 492.0 | 710.1 | 15,840.9 | unknown | 875.8 | 2.29x |
| php-9 | UNSAT | 124,337 | 1,620,302 | 3,343.6 | 4,323.3 | 5,344.3 | timeout | unknown | 7,681.0 | 2.30x |
| tseitin-n30-s1 | UNSAT | 114,971 | 946,909 | 429.2 | 547.6 | 882.0 | 26,340.1 | unknown | 985.7 | 2.30x |
| mchess-10 | UNSAT | 8,015 | 215,803 | 59.9 | 74.6 | 215.7 | 2,828.2 | 1,556.1 | 128.5 | 2.15x |
| mchess-12 | UNSAT | 63,338 | 1,673,166 | 621.7 | 810.6 | 1,100.6 | 31,918.1 | unknown | 1,348.8 | 2.17x |
| ramsey-3-4-n9 | UNSAT | 10,916 | 118,513 | 75.8 | 100.7 | 277.9 | 2,654.3 | unknown | 174.0 | 2.30x |
| ramsey-4-4-n17 | SAT | 3,503 | 46,085 | 22.2 | 27.9 | 148.5 | 832.4 | 15.9 | 48.3 | 2.17x |
| sudoku16-c50-s1 | SAT | 2 | 4,145 | 8.9 | 6.4 | 68.3 | 207.1 | unknown | 12.0 | 1.36x |
| queens-32 | SAT | 130 | 5,779 | 2.5 | 3.6 | 76.8 | 170.1 | 35.6 | 8.0 | 3.15x |
| queens-48 | SAT | 165 | 12,222 | 16.0 | 10.0 | 111.7 | 419.8 | unknown | 25.0 | 1.56x |
| color3-n500-m1200-s1 | SAT | 13,807 | 3,203,928 | 407.5 | 477.0 | 833.6 | 21,887.3 | unknown | 787.8 | 1.93x |
| color3-n600-m1440-s2 | SAT | 34,423 | 8,962,178 | 1,233.9 | 1,514.2 | 2,117.4 | 61,939.0 | unknown | 2,442.0 | 1.98x |
| mulmiter-6 | UNSAT | 11,941 | 1,517,135 | 204.8 | 249.0 | 460.0 | 8,881.5 | unknown | 422.1 | 2.06x |
| mulmiter-7 | UNSAT | 60,225 | 9,867,935 | 1,446.6 | 1,705.8 | 2,291.6 | 56,269.5 | unknown | 2,812.4 | 1.94x |

| Entrant | Done | Solve s | Wall s | CPU s | Peak RSS MiB | ALLOC MiB | Mprops/s | Kconflicts/s | Total vs C | Median vs C |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| C -O3 | 21/21 | 10.58 | 11.35 | 10.53 | 4.5 | n/a | 3.41 | 61.5 | 1.00x | 1.00x |
| Go | 21/21 | 13.39 | 14.42 | 13.38 | 10.5 | n/a | 2.70 | 48.6 | 1.27x | 1.29x |
| Node.js | 21/21 | 19.54 | 23.30 | 21.93 | 77.3 | n/a | 1.85 | 33.3 | 1.85x | 2.42x |
| Python | 20/21 | 333.40 | 336.91 | 333.18 | 57.1 | n/a | 0.10 | 1.6 | 46.05x | 41.92x |
| Alien origin/main | 5/21 | 1.82 | 2.29 | 2.03 | 28.8 | 30.4 | - | - | 6.83x | 1.62x |
| Alien | 21/21 | 22.77 | 23.87 | 22.95 | 69.0 | 335.0 | 1.59 | 28.6 | 2.15x | 2.16x |

Every row above was certified before timing (SAT models re-evaluated, UNSAT DRAT proofs replayed) and every
timed entrant reported identical counters (the previous engine runs a different search, so it has no throughput
columns). The previous engine finishes 5 of the 21 instances within its limits, taking 1.82 s on them against
0.58 s for the flat engine: its different search is faster on three small SAT instances and 12x slower on
mchess-10. The flat engine finishes all 21.
Search allocates nothing and never collects: `ALLOC` is arena storage (largest on php-9, whose clause database
grows to tens of thousands of long learnt clauses), and there are no garbage collections on any instance.

**Where the time goes.** `perf record` on the Alien entrant attributes 68% to 84% of the time to propagation
(rand3-n200 UNSAT 74%, php-8 84%, tseitin-n30 68%), 7% to 15% to conflict analysis and minimization, 2% to 8% to
the activity heap, and at most 1.5% each to backtracking, clause database reduction and arena growth. The remaining
gap to C is code generation in the propagation loop: the engine runs about 7x C's instructions at about 2.8 IPC.
Each in-place `put` on the arena costs about 25 instructions (sandbox and nursery ownership checks, bounds and
`i32` range checks), each `i32-vec-ref` about 9 (bounds check, tagging and a redundant sign extension), and each
non-inlined call about 25; a watch move does 7 writes and about 12 reads.

**Soundness.** `./bench/sat/differential.aln --count 1000 --sanitize --baseline-rev origin/main --fuzz 60000`
(with a sanitizer-capable `--cc`): the -O1, -O2 GC64K and AArch64 -O2 (qemu-aarch64) builds print output
byte-identical to -O2 on all 2,231 runs over 1,013 instances; all 2,231 runs match the ASan+UBSan C comparator on
status and all six counters (budgeted runs included) with no sanitizer report; all 1,621 definite Alien answers are
certified in process, all 420 C models re-check and all 593 C DRAT refutations replay; the legacy API agrees on
1,013 of 1,013; and the previous engine agrees on all 967 of its definite answers (46 unknown within its limits).
The fuzzer's 60,000 mutated DIMACS texts (14,479 parse, 14,055 SAT or UNSAT answers certified, 424 budgeted
unknowns) finish in 3.2 s with no raise and a 38 MiB peak RSS.
