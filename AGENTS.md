# Alien-Sci Agent Operating Rules (`AGENTS.md`)

All general Alien language, compiler, verification, performance, review, and public OSS hygiene rules live canonically in [`alienlang/alien/AGENTS.md`](https://github.com/alienlang/alien/blob/main/AGENTS.md) and its role guides ([`docs/agent-roles/`](https://github.com/alienlang/alien/tree/main/docs/agent-roles)). Follow them in full here rather than duplicating them.

## Repo-Specific Scope & Rules (`alienlang/alien-sci`)

- **Scope:** Specialized scientific, numerical, signal-processing, domain-engineering, and HPC/math library suites (`lib/`), tests (`tests/`), and benchmarks (`bench/`) built on top of `alienlang/alien`.
- **Pure Alien First:** Write all scientific kernels, tests, and benchmark harnesses in Pure Alien (`.aln`, or Typed Alien-S `.als` where zero-GC/C-ABI/SIMD inner loops require it). Zero unreviewed C/Python fallbacks.
- **Correctness & Determinism:** Preserve bit-exact or documented ULP bounds against reference numerical baselines, pass `make test` and all suite checks before pushing, and keep `STRICT_IP_HITS=0`, clean ASCII (no em/en dashes), and zero Markdown/HTML tables.
- **Commit & Review Hygiene:** Require independent cross-family review (`0C/0H/0M`) before pushing to `main`; use canonical `Yariv Sadan <12111+yariv@users.noreply.github.com>` author/committer with `Co-authored-by: alienlang-bot[bot] <373006809+alienlang-bot[bot]@users.noreply.github.com>`.

## Mandatory Upstreaming to `alienlang/alien`

- **Upstream General Improvements:** Whenever work in `alienlang/alien-sci` uncovers a compiler bug, missing optimization/SIMD lowering, general-purpose stdlib primitive, math/linear-algebra building block, verification improvement, or tooling gap that benefits all Alien users, **upstream it cleanly to [`alienlang/alien`](https://github.com/alienlang/alien)** instead of keeping local workarounds or forked copies here.
- **Keep Boundaries Clean:** Keep domain-specialized scientific suites here in `alienlang/alien-sci`, and pin/consume upstream `alienlang/alien` cleanly.
