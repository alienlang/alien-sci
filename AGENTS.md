# Alien-Sci Agent Operating Rules (`AGENTS.md`)

This repository follows the canonical Alien engineering standards defined in
`alienlang/alien`. Read the upstream instructions and relevant role playbooks
before making changes rather than duplicating them here:

- [Alien AGENTS.md](https://github.com/alienlang/alien/blob/main/AGENTS.md)
- [Performance playbook](https://github.com/alienlang/alien/blob/main/docs/agent-roles/perf.md)
- [Compiler playbook](https://github.com/alienlang/alien/blob/main/docs/agent-roles/compiler.md)
- [Reviewer playbook](https://github.com/alienlang/alien/blob/main/docs/agent-roles/reviewer.md)
- [Language migration playbook](https://github.com/alienlang/alien/blob/main/docs/agent-roles/burndown.md)
- [Docs and CI playbook](https://github.com/alienlang/alien/blob/main/docs/agent-roles/docs-ci.md)

## Repository-Specific Scope and Boundaries (`alienlang/alien-sci`)

- **Scope:** Specialized scientific, numerical, signal-processing,
  domain-engineering, computational-geometry, operations-research, and HPC/math
  library suites (`lib/`), tests (`tests/`), and multi-language benchmark
  suites (`bench/`) built on top of `alienlang/alien`.
- **Pure Alien First:** Write all scientific kernels, tests, and benchmark
  harnesses in Pure Alien (`.aln`, or Typed Alien-S `.als` where zero-GC /
  C-ABI / SIMD inner loops require it). Keep all library modules capability-free
  (`--strict-types --caps none`).
- **Narrow Non-`.aln` Allowlist:** Only existing multi-language reference
  baselines matching `bench/<suite>/*.{c,h,go,js,cjs,mjs,py,rs}` (one directory
  level under `bench/`) and the 4 exact `tests/data/*_reference.py` oracle
  scripts are allowlisted in `.alien-repo.sexp`. Zero unallowlisted non-`.aln`
  code or scripts anywhere else.
- **Correctness and Determinism:** Preserve bit-exact or documented ULP bounds
  against reference numerical baselines and keep `make check`, `make test-smoke`,
  and `make test` green before pushing.

## Mandatory Upstreaming Policy

- General-purpose improvements to the Alien language, compiler, optimization /
  SIMD lowering, core standard library, runtime, verification, or shared
  developer tooling MUST be upstreamed cleanly to
  `https://github.com/alienlang/alien`.
- Do not fork or keep private workarounds for general Alien compiler, stdlib,
  or runtime fixes in this repository. Pin the upstream commit SHA in
  `ALIEN_REV` and update it once the upstream fix lands on `alienlang/alien`
  `main`.

## Hooks, Checks, and Commit Discipline

- Run `make ALIEN_DIR=/path/to/alien install-hooks` once per clone or worktree
  to install the immutable trusted hook snapshot and 5-binary Alien toolchain
  outside the working tree (`<git-common-dir>/alien-trusted-hooks.d/v-<sha256-16>`).
  `make install-hooks` snapshots `ALIEN_DIR`; contributors should ensure their
  `ALIEN_DIR` checkout matches `ALIEN_REV` for CI parity.
- Trusted-base CI bootstrap: introducing `.github/workflows/pre-push-gate.yml`
  (mirrored byte-identically at `tools/ci/pre-push-gate.yml`) is verified by
  unanimous 3-LLM review before landing on `main`, after which
  `pull_request_target` enforces trusted-base checks on every subsequent PR.
- Run `make ALIEN_DIR=/path/to/alien check` and `make ALIEN_DIR=/path/to/alien test`
  (or `make ALIEN_DIR=/path/to/alien ci`) before pushing.
- NEVER pass `--no-verify` or bypass `pre-commit` / `pre-push` checks.
- Keep `STRICT_IP_HITS=0` everywhere (zero internal hostnames, session UUIDs,
  private links, or secrets).
- Use clean 7-bit ASCII English everywhere: zero em dashes, zero en dashes,
  and zero Markdown or HTML tables.
- Keep every source file at or below 3,000 physical lines, with one stricter
  tier (`lib/` at or below 2,000 lines) and one legacy exception:
  `tests/stdlib/optim/combopt_edge_test.aln` (3,672 lines at audit) carries a
  downward-only cap that follows the file down as it shrinks and stops at the
  standard 3,000-line floor. The file has to exist at the base for that ratchet
  to apply, and an empty base blob counts as existing, so it never earns the
  original legacy allowance back. Keep every function at
  or below 150 lines (target 80-100; a function already over 150 at the base
  carries a downward-only allowance and can't grow or gain a peer) with a 1-2
  line `;;` docblock directly
  above it, and every directory at or below 50 direct tracked files (with a
  no-growth ratchet for pre-existing legacy directories and strict `<= 50` on
  `--bootstrap`).
- Keep zero quadratic Big-O trap growth in `lib/` and `tests/`: the gate
  refuses only newly introduced or increased recursive-snoc, char-cat, and
  map-keys-scan hits vs the base version (pre-existing audited hits never
  block unrelated edits, although `--bootstrap` has no base to compare
  against and so counts every hit as new); `make bigo-ratchet` re-counts full-repo totals
  against the pinned 40/17/0 audit baselines (run from the repo root).
- Keep every test reachable: any `tests/` source must be discovered by
  `tests/run_sci_tests.aln` (which excludes `tests/data/` entirely, so a
  `*_test.aln` under `tests/data/` is refused as never-run), be one of its two
  explicit helpers (`tests/run_sci_tests.aln`,
  `tests/stdlib/optim/smt_euf_proof_time.aln`), or be one of the three
  allowlisted reference scripts under `tests/data/`
  (`cryst_debye_reference.aln`, `milp_reference_checks.aln`, and
  `tsa_reference_series.aln`).
- Format all `.aln` and `.als` files with `alien-fmt --check`.

## Canonical Commit Identity and Review Trailers

- Author and Committer identity:
  `Yariv Sadan <12111+yariv@users.noreply.github.com>`
  (or an email explicitly allowlisted via `ALIEN_ALLOWED_AUTHOR_EMAILS`).
- Bot-authored commits must include:
  `Co-authored-by: alienlang-bot[bot] <373006809+alienlang-bot[bot]@users.noreply.github.com>`
- Public commits must not include a review trailer anywhere in the message.
  Independent review still gates every push, but the record stays private, so
  the gate refuses the trailer itself rather than checking who it names.
- Pin the exact 40-hex upstream `alienlang/alien` commit SHA in `ALIEN_REV` so
  local development and CI build against the same verified toolchain revision.
