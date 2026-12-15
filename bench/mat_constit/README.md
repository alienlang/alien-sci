# Continuum constitutive material-models benchmark

Run `./bench/mat_constit/run.aln <scratch-parent> <logical-cpu> [rounds] [out-json]` from the repository root after `make tools`. The runner requires `alien-run` in `PATH` and checks all six language arms before writing a result. Override tool paths with `MAT_CC`, `MAT_CLANG`, `MAT_RUSTC`, `MAT_GO`, `MAT_NODE`, and `MAT_PYTHON`. Python requires NumPy; Clang requires its ASan, UBSan, and LSan runtimes. The recorded medians, per-round samples, and `uptime` snapshots live in [`results.json`](results.json).

## Workloads

- Ogden hyperelasticity: 5,000 3D Gauss points evaluated under a Flory-split 3-term Ogden rubber model (`mu = [0.63, 0.012, -0.01]`, `alpha = [1.3, 5.0, -2.0]`, `kappa = 12.0`), computing strain energy density, 2nd Piola-Kirchhoff stress, Cauchy stress, and the full 6x6 symmetric material tangent via 3x3 symmetric Jacobi eigendecomposition and exact L'Hopital equal-stretch limits (every 50th point is a degenerate equal-stretch state).
- J2 Voce + Armstrong-Frederick plasticity: 50 Gauss points x 200 non-proportional 3D cyclic strain increments (`E = 210000`, `nu = 0.3`, `sigma_y0 = 250`, `H_iso = 1500`, `Q_inf = 180`, `delta = 15`, `C_kin = 12000`, `gamma_kin = 60`), solving the exact non-proportional backward-Euler radial return equation by bracketed Newton-Raphson and assembling the exact 6x6 consistent algorithmic tangent and plastic dissipation at every increment.
- Prony linear viscoelasticity: 100 Gauss points x 500 non-uniform time steps under a 6-branch Generalized Maxwell Prony series (`G0 = 1000`, `K0 = 2500`, `g = [0.18, 0.16, 0.14, 0.11, 0.08, 0.06]`, `tau = [0.005, 0.02, 0.08, 0.35, 1.5, 6.0]`), performing exact Simo-Hughes exponential hereditary branch updates, exact closed-form branch dissipation, and 6x6 consistent viscoelastic tangents.

All six arms execute the same deterministic fixture generation and hash every output lane into a wrapping 32-bit FNV-1a checksum with ties rounded away from zero. Expected checksums are `2399893071`, `2894830157`, and `2980108880`.

## Measurement

The runner pins one logical CPU, sets single-thread library environment variables, rotates arm order each round, and records `uptime` around every round. Process start and warmup are excluded; fixture construction and full output checksums are included.

- Alien: `-O2 --strict-types --caps io`, calling the checked public `mat_hyper`, `mat_plastic`, and `mat_visco` APIs.
- C: `-std=c11 -O3 -march=native -ffp-contract=fast -lm`.
- Rust: `--edition=2021 -C opt-level=3 -C target-cpu=native`.
- Go: `GOAMD64=v3` with `CGO_ENABLED=0`.
- Node: warmed with 500 kernel invocations per workload plus three full-size passes, using `Float64Array`, `Math.imul`, and `performance.now()` (zero `BigInt`).
- Python/NumPy: vectorized across Gauss points and branches using the actual interpreter executable (`sys.executable`) rather than a launch wrapper.
- Clang C11 separately verifies the C baseline under `-Wall -Wextra -Werror -fsanitize=address,undefined,leak -fno-sanitize-recover=all`.

## Open Compiler Optimization Opportunities (Active WIP)

On the current compiler (`build/alien -O2`, `0ea307e1e6`, pinned CPU 28, 5 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, all arms `med/min <= 1.071`, see [`results.json`](results.json)), Alien ranks **`#1` overall on Prony linear viscoelasticity** (**7.73 ms** vs C `9.26 ms` [1.20x] / Rust `10.48 ms` [1.36x]). Both Ogden hyperelasticity (**3.53 ms**, beating Rust `4.14 ms` [1.17x], Go `5.36 ms`, Node `5.51 ms`, Python `55.24 ms`; regressed from `2.52 ms` on prior main / `1.88 ms` pre-`a787955efd` to `+0.9%` behind C `3.50 ms`, Active WIP) and J2 plasticity (**3.08 ms**, beating Go `3.33 ms`, Node `3.74 ms`, Python `143.67 ms`; regressed from `2.27 ms` pre-`a787955efd`, Active WIP vs C `2.15 ms` / Rust `2.35 ms`) retain compiler-level PTW headroom verified in `--emit-air-l`:

- **Multi-buffer PTW (`> 2` proven-writable `!f64-vec` parameters; post-`a787955efd`/`2aa6b8491c` regression on `w0` Ogden and `w1` J2):** `xa-air-ptw-pick-params` currently specializes at most two mutable packed vectors per `__pwf` twin. As a result, `mat-j2-history` (5 output arrays + workspace) packs intermediate per-step state into a scratch buffer and unpacks in secondary passes, whereas C/Rust write directly to all output arrays in one pass.
- **Hardware FMA (`vfmadd231sd`/`vfmadd231pd`) and 256-bit AVX2 fixed-size micro-kernel vectorization:** GCC 15.2.1 (`-O3 -march=native -ffp-contract=fast`) emits FMA across the 3x3 Jacobi eigensolver, Ogden spectral sums, and J2 return-mapping inner math, and vectorizes 6x6 tangent writes via 256-bit `vmovupd ymm` instead of 36 scalar `movsd` stores with variable-offset bounds checks.

