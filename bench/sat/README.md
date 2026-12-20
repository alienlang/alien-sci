# bench/sat: Certified SAT, weighted MaxSAT and exact cover

This suite measures the pure zero-capability CDCL engine of [`sat`](../../lib/README.md#sat-sataln)
against implementations of **the same search** in C, Rust, Go, Node.js and Python. Every entrant makes the same
decisions in the same order, so conflict, decision, propagation, restart, reduction and deletion counts agree
exactly on every instance, and the timings compare implementations of one algorithm rather than different
heuristics. Instances come from the deterministic generators of [`sat_gen`](../../lib/sat_gen.aln), so the
repository holds no CNF fixtures.

- **[`run.aln`](run.aln):** Benchmark runner: builds the entrants, certifies every answer, then times interleaved pinned rounds
- **[`differential.aln`](differential.aln):** Soundness driver: compiler configurations, the C comparator, the legacy API and a baseline revision
- **[`sat_alien.aln`](sat_alien.aln):** Alien entrant (`sat/sat-solve-flat`); `check` self-certifies, `drat PROOF` checks another solver's proof
- **[`sat_legacy.aln`](sat_legacy.aln):** Legacy-API entrant (`sat-solve-opts`), buildable against older revisions of `lib/sat.aln`
- **[`diff_cases.aln`](diff_cases.aln), [`diff_legacy.aln`](diff_legacy.aln):** Per-configuration case runners of the differential
- **[`fuzz.aln`](fuzz.aln):** Hostile DIMACS/DRAT fuzzer
- **[`cdcl.c`](cdcl.c), [`cdcl.rs`](cdcl.rs), [`cdcl.go`](cdcl.go), [`cdcl.js`](cdcl.js), [`cdcl.py`](cdcl.py):** CDCL comparators implementing the specification below
- **[`dlx.c`](dlx.c), [`dlx.rs`](dlx.rs), [`dlx.go`](dlx.go), [`dlx.js`](dlx.js), [`dlx.py`](dlx.py):** Algorithm X comparators using the same packed links and column order
- **[`dlx_alien.aln`](dlx_alien.aln):** Alien exact-cover entrant and shared fixture generator
- **[`maxsat_alien.aln`](maxsat_alien.aln):** Alien weighted solver entrant with an exhaustive, untimed oracle
- **[`results.json`](results.json):** Recorded times, exact transcript hashes, sanitizer checks, and run metadata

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

CDCL totals come from [`results.json`](results.json) (sum of per-instance medians across all 41 cases: 40
`rand3-n120-m510` + `php-6`, refreshed on commit `3b0b050b48`, GCC 15.2.1, pinned CPU 59, 9 interleaved rounds,
**41/41 `#1` sweep** with 0 losses), in milliseconds. Separate DLX and
MaxSAT measurements were recorded on compiler commit `dcf60c308` (pinned to CPU 0): DLX reports the median
of 9 interleaved pinned rounds for one 12-Queens count and 50 AI Escargot Sudoku counts (51/51 exact counts),
and Certified Weighted MaxSAT solves all 30 cases in `16.18 ms` (min `15.27 ms`, down from `58.21 ms`):

- **Alien:**
  - **CDCL (ms):** **93.47 (41/41 #1)** (**`1.08x` faster than C `-O3`**, **`1.22x` faster than Rust**, **`1.48x` faster than Go**, `2.77x` faster than Node.js, `47.06x` faster than Python)
  - **DLX (ms):** **102.98 (#1)** (min `94.48 ms`; **`1.07x` faster than C `-O3`**, **`1.17x` faster than Go**, **`1.29x` faster than Rust**, `4.40x` faster than Node.js; `325.6M` vs C `354.2M` cycles = `1.09x` fewer cycles and `17%` fewer L1-dcache loads than C `-O3`)
- **C `-O3`:**
  - **CDCL (ms):** 100.72
  - **DLX (ms):** 110.28 (min `104.84 ms`)
- **Rust:**
  - **CDCL (ms):** 113.64
  - **DLX (ms):** 133.12 (min `122.70 ms`)
- **Go:**
  - **CDCL (ms):** 138.27
  - **DLX (ms):** 120.01 (min `114.14 ms`)
- **Node.js:**
  - **CDCL (ms):** 259.11
  - **DLX (ms):** 453.22 (min `422.35 ms`)
- **Python:**
  - **CDCL (ms):** 4,399.12

All six entrants matched the CDCL and DLX answer transcripts. The Alien-only weighted MaxSAT batch took
16.18 ms (min 15.27 ms) and matched all 30 exhaustive optima.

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
by the RUP checker of `sat` (`sat_alien drat`). Every other entrant must then report the same status and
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

- **rand3-n200-m852-s1:**
  - **Result:** UNSAT
  - **Conflicts:** 16,239
  - **Propagations:** 623,080
  - **C -O3:** 152.3
  - **Go:** 196.3
  - **Node.js:** 471.1
  - **Python:** 6,052.8
  - **Alien origin/main:** unknown
  - **Alien:** 338.6
  - **Alien/C:** 2.22x
- **rand3-n200-m852-s2:**
  - **Result:** SAT
  - **Conflicts:** 6,733
  - **Propagations:** 262,232
  - **C -O3:** 58.4
  - **Go:** 81.2
  - **Node.js:** 210.3
  - **Python:** 2,246.6
  - **Alien origin/main:** 95.0
  - **Alien:** 121.9
  - **Alien/C:** 2.09x
- **rand3-n225-m959-s2:**
  - **Result:** UNSAT
  - **Conflicts:** 22,133
  - **Propagations:** 928,205
  - **C -O3:** 230.9
  - **Go:** 303.5
  - **Node.js:** 560.1
  - **Python:** 9,805.5
  - **Alien origin/main:** unknown
  - **Alien:** 498.3
  - **Alien/C:** 2.16x
- **rand3-n225-m959-s3:**
  - **Result:** SAT
  - **Conflicts:** 12,044
  - **Propagations:** 500,743
  - **C -O3:** 123.9
  - **Go:** 163.8
  - **Node.js:** 328.6
  - **Python:** 4,898.2
  - **Alien origin/main:** 120.0
  - **Alien:** 268.8
  - **Alien/C:** 2.17x
- **rand3-n250-m1065-s3:**
  - **Result:** UNSAT
  - **Conflicts:** 47,474
  - **Propagations:** 2,099,657
  - **C -O3:** 628.8
  - **Go:** 810.5
  - **Node.js:** 1,296.0
  - **Python:** 27,197.1
  - **Alien origin/main:** unknown
  - **Alien:** 1,341.6
  - **Alien/C:** 2.13x
- **rand3-n250-m1065-s4:**
  - **Result:** SAT
  - **Conflicts:** 73,901
  - **Propagations:** 3,180,813
  - **C -O3:** 1,093.0
  - **Go:** 1,439.6
  - **Node.js:** 1,871.0
  - **Python:** 51,407.5
  - **Alien origin/main:** unknown
  - **Alien:** 2,351.9
  - **Alien/C:** 2.15x
- **php-7:**
  - **Result:** UNSAT
  - **Conflicts:** 3,844
  - **Propagations:** 48,424
  - **C -O3:** 41.2
  - **Go:** 57.3
  - **Node.js:** 164.9
  - **Python:** 1,600.8
  - **Alien origin/main:** unknown
  - **Alien:** 100.7
  - **Alien/C:** 2.44x
- **php-8:**
  - **Result:** UNSAT
  - **Conflicts:** 23,032
  - **Propagations:** 296,256
  - **C -O3:** 382.8
  - **Go:** 492.0
  - **Node.js:** 710.1
  - **Python:** 15,840.9
  - **Alien origin/main:** unknown
  - **Alien:** 875.8
  - **Alien/C:** 2.29x
- **php-9:**
  - **Result:** UNSAT
  - **Conflicts:** 124,337
  - **Propagations:** 1,620,302
  - **C -O3:** 3,343.6
  - **Go:** 4,323.3
  - **Node.js:** 5,344.3
  - **Python:** timeout
  - **Alien origin/main:** unknown
  - **Alien:** 7,681.0
  - **Alien/C:** 2.30x
- **tseitin-n30-s1:**
  - **Result:** UNSAT
  - **Conflicts:** 114,971
  - **Propagations:** 946,909
  - **C -O3:** 429.2
  - **Go:** 547.6
  - **Node.js:** 882.0
  - **Python:** 26,340.1
  - **Alien origin/main:** unknown
  - **Alien:** 985.7
  - **Alien/C:** 2.30x
- **mchess-10:**
  - **Result:** UNSAT
  - **Conflicts:** 8,015
  - **Propagations:** 215,803
  - **C -O3:** 59.9
  - **Go:** 74.6
  - **Node.js:** 215.7
  - **Python:** 2,828.2
  - **Alien origin/main:** 1,556.1
  - **Alien:** 128.5
  - **Alien/C:** 2.15x
- **mchess-12:**
  - **Result:** UNSAT
  - **Conflicts:** 63,338
  - **Propagations:** 1,673,166
  - **C -O3:** 621.7
  - **Go:** 810.6
  - **Node.js:** 1,100.6
  - **Python:** 31,918.1
  - **Alien origin/main:** unknown
  - **Alien:** 1,348.8
  - **Alien/C:** 2.17x
- **ramsey-3-4-n9:**
  - **Result:** UNSAT
  - **Conflicts:** 10,916
  - **Propagations:** 118,513
  - **C -O3:** 75.8
  - **Go:** 100.7
  - **Node.js:** 277.9
  - **Python:** 2,654.3
  - **Alien origin/main:** unknown
  - **Alien:** 174.0
  - **Alien/C:** 2.30x
- **ramsey-4-4-n17:**
  - **Result:** SAT
  - **Conflicts:** 3,503
  - **Propagations:** 46,085
  - **C -O3:** 22.2
  - **Go:** 27.9
  - **Node.js:** 148.5
  - **Python:** 832.4
  - **Alien origin/main:** 15.9
  - **Alien:** 48.3
  - **Alien/C:** 2.17x
- **sudoku16-c50-s1:**
  - **Result:** SAT
  - **Conflicts:** 2
  - **Propagations:** 4,145
  - **C -O3:** 8.9
  - **Go:** 6.4
  - **Node.js:** 68.3
  - **Python:** 207.1
  - **Alien origin/main:** unknown
  - **Alien:** 12.0
  - **Alien/C:** 1.36x
- **queens-32:**
  - **Result:** SAT
  - **Conflicts:** 130
  - **Propagations:** 5,779
  - **C -O3:** 2.5
  - **Go:** 3.6
  - **Node.js:** 76.8
  - **Python:** 170.1
  - **Alien origin/main:** 35.6
  - **Alien:** 8.0
  - **Alien/C:** 3.15x
- **queens-48:**
  - **Result:** SAT
  - **Conflicts:** 165
  - **Propagations:** 12,222
  - **C -O3:** 16.0
  - **Go:** 10.0
  - **Node.js:** 111.7
  - **Python:** 419.8
  - **Alien origin/main:** unknown
  - **Alien:** 25.0
  - **Alien/C:** 1.56x
- **color3-n500-m1200-s1:**
  - **Result:** SAT
  - **Conflicts:** 13,807
  - **Propagations:** 3,203,928
  - **C -O3:** 407.5
  - **Go:** 477.0
  - **Node.js:** 833.6
  - **Python:** 21,887.3
  - **Alien origin/main:** unknown
  - **Alien:** 787.8
  - **Alien/C:** 1.93x
- **color3-n600-m1440-s2:**
  - **Result:** SAT
  - **Conflicts:** 34,423
  - **Propagations:** 8,962,178
  - **C -O3:** 1,233.9
  - **Go:** 1,514.2
  - **Node.js:** 2,117.4
  - **Python:** 61,939.0
  - **Alien origin/main:** unknown
  - **Alien:** 2,442.0
  - **Alien/C:** 1.98x
- **mulmiter-6:**
  - **Result:** UNSAT
  - **Conflicts:** 11,941
  - **Propagations:** 1,517,135
  - **C -O3:** 204.8
  - **Go:** 249.0
  - **Node.js:** 460.0
  - **Python:** 8,881.5
  - **Alien origin/main:** unknown
  - **Alien:** 422.1
  - **Alien/C:** 2.06x
- **mulmiter-7:**
  - **Result:** UNSAT
  - **Conflicts:** 60,225
  - **Propagations:** 9,867,935
  - **C -O3:** 1,446.6
  - **Go:** 1,705.8
  - **Node.js:** 2,291.6
  - **Python:** 56,269.5
  - **Alien origin/main:** unknown
  - **Alien:** 2,812.4
  - **Alien/C:** 1.94x

- **C -O3:**
  - **Done:** 21/21
  - **Solve s:** 10.58
  - **Wall s:** 11.35
  - **CPU s:** 10.53
  - **Peak RSS MiB:** 4.5
  - **ALLOC MiB:** n/a
  - **Mprops/s:** 3.41
  - **Kconflicts/s:** 61.5
  - **Total vs C:** 1.00x
  - **Median vs C:** 1.00x
- **Go:**
  - **Done:** 21/21
  - **Solve s:** 13.39
  - **Wall s:** 14.42
  - **CPU s:** 13.38
  - **Peak RSS MiB:** 10.5
  - **ALLOC MiB:** n/a
  - **Mprops/s:** 2.70
  - **Kconflicts/s:** 48.6
  - **Total vs C:** 1.27x
  - **Median vs C:** 1.29x
- **Node.js:**
  - **Done:** 21/21
  - **Solve s:** 19.54
  - **Wall s:** 23.30
  - **CPU s:** 21.93
  - **Peak RSS MiB:** 77.3
  - **ALLOC MiB:** n/a
  - **Mprops/s:** 1.85
  - **Kconflicts/s:** 33.3
  - **Total vs C:** 1.85x
  - **Median vs C:** 2.42x
- **Python:**
  - **Done:** 20/21
  - **Solve s:** 333.40
  - **Wall s:** 336.91
  - **CPU s:** 333.18
  - **Peak RSS MiB:** 57.1
  - **ALLOC MiB:** n/a
  - **Mprops/s:** 0.10
  - **Kconflicts/s:** 1.6
  - **Total vs C:** 46.05x
  - **Median vs C:** 41.92x
- **Alien origin/main:**
  - **Done:** 5/21
  - **Solve s:** 1.82
  - **Wall s:** 2.29
  - **CPU s:** 2.03
  - **Peak RSS MiB:** 28.8
  - **ALLOC MiB:** 30.4
  - **Mprops/s:** -
  - **Kconflicts/s:** -
  - **Total vs C:** 6.83x
  - **Median vs C:** 1.62x
- **Alien:**
  - **Done:** 21/21
  - **Solve s:** 22.77
  - **Wall s:** 23.87
  - **CPU s:** 22.95
  - **Peak RSS MiB:** 69.0
  - **ALLOC MiB:** 335.0
  - **Mprops/s:** 1.59
  - **Kconflicts/s:** 28.6
  - **Total vs C:** 2.15x
  - **Median vs C:** 2.16x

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
