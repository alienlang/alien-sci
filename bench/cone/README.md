# Dense conic optimization benchmark

Build the Alien tools, then run from the repository root:

```sh
PATH="$PWD/build:$PATH" ALIEN_CONE_CPU=0 ./bench/cone/run.aln
```

Set `ALIEN_CONE_CPU` to one available, quiet CPU and `ALIEN_CONE_ROUNDS` to
3–30 rounds (default 5). `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`,
`ALIEN_GO_BIN`, `ALIEN_NODE_BIN` and `ALIEN_PYTHON_BIN` override tool paths.
Python needs NumPy; the sanitizer compiler needs ASan, UBSan and LSan runtime
libraries. The runner fails closed instead of printing a partial comparison.

Every arm receives the same deterministic P, q, A, b and cone partition.
The three workloads are:

- **portfolio**: 20 independent cold solves of one 32-asset Markowitz SOCP.
  Two return groups have optimal weights 3/64 and 1/64 and objective -7/8.
- **ball**: one minimum enclosing ball in 12 dimensions. Twenty-four axial
  support points and forty interior points give a known radius of one.
- **qp**: one 64-variable, 128-inequality box QP with a tridiagonal Hessian
  and a known mixture of active and inactive constraints.

Alien uses homogeneous primal-dual interior-point steps with original-scale
witness certification and a general-purpose automatic dense-to-CSR KKT solver
path (enabled whenever matrix density `nnz <= 25%` of `rows * cols`, avoiding
zero-entry work in matvec, symmetric rank-k Schur assembly, and KKT checks
without changing the public dense API). The five comparison arms independently
implement the same convex cone projection ADMM algorithm with fixed rho,
over-relaxation, and a fresh dense factorization. NumPy uses an inverse of that
fixed matrix; the other reference arms use triangular solves. The comparison is
of solver implementations, not a language-only comparison or a Clarabel
sparsity test. The reference arms are for feasible problems, not infeasibility
detection.

Pass `--out-json <path>` or set `ALIEN_OUT_JSON=<path>` to write structured
schema-1 results (median timings, tool versions, sanitizer status, and exact
SHA-256 fingerprints) to `bench/cone/results.json`.

Each process warms up with one discarded solve, then measures the full requested
batch without warm starts. Times exclude process startup, fixture parsing and
output formatting, but include solver setup, factorization, and KKT checks.
All arms set tolerance `2e-10`: Alien applies it relative to the residual's
scale, while the ADMM references use an absolute test. Processes are pinned to
one CPU and the first
arm rotates between rounds. The runner checks exact agreement of the objective
and every primal coordinate rounded to the `1e-7` grid, including all twenty
portfolio solves, and prints SHA-256 of each common fingerprint. It also records
host load before and after timing and runs the C reference under all three
sanitizers before admitting a timing sample.
