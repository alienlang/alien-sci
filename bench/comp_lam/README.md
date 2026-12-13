# Composite mechanics benchmarks

Run from the repository root after building the Alien toolchain:

```sh
PATH="$PWD/build:$PATH" ./bench/comp_lam/run.aln /tmp 0 7
```

Choose an allowed, idle CPU instead of `0` if needed. `COMP_CC`, `COMP_CLANG`, `COMP_RUSTC`, `COMP_GO`, `COMP_NODE`, and `COMP_PYTHON` can point to alternate executables. Use a Python with NumPy and a Clang with sanitizer runtimes. The runner records medians and raw timings in [results.json](results.json) after six checksum matches and a clean C11 ASan, UBSan, and LSan run. All arms are pinned to one logical CPU, use a full untimed warmup, and include quantization in their timings. Node also does 500 short warmup calls per workload, reuses typed arrays, and uses exact `Number` integers without `BigInt`. Python batches the same arithmetic using NumPy.

- **Laminate:** 5,000 symmetric 16-ply layups. Assemble full `ABD`, solve an angled membrane load by diagonally scaled Cholesky, and search all 16 plies for Tsai-Wu and Hashin factors. Because the layup is symmetric and there are no applied moments or environmental loads, no through-ply stress gradient exists. The checksum includes `A11`, `D11`, and both first-ply factors.
- **Plate:** 400 specially orthotropic SSSS plates. Evaluate the uniform-load deflection and all three moments using odd Navier modes in a 25×25 grid; minimize the biaxial buckling load over the full grid. The comparison baselines fuse the two modal loops; Alien times separate checked production calls.
- **Fracture:** 10,000 alternating CT and SENB specimens with Paris and Forman laws. All fixtures converge on the first embedded Gauss–Kronrod 10/21 panel. A changed fixture requiring additional subdivision fails the benchmark instead of timing different numerical work across arms.

The arms use the same analytical models, input fixtures, quadrature nodes, and native-width checksums. Alien includes the public API's record, domain, and resource validation; the comparison programs specialize trusted fixtures. This difference is especially relevant to the laminate timings. The checksums are `941935816859`, `1087251051`, and `48018912296`.

## Accuracy reference notes

`python3 bench/comp_lam/oracle.py` regenerates the fatigue reference values with independent 64- and 96-node Gauss–Legendre rules in 78-digit decimal arithmetic. It requires the two rules to agree to 65 digits. It is not part of measured timing.

The square SSSS Navier center sum through 31 odd modes on each axis is `0.0040623526749056 q a^4/D`. It differs from the infinite-series constant by `1.42e-11`; the 63-odd-mode sum is within `4.12e-13`. The square SCSC uniform-load center coefficient is `0.0019171379910`, so the rounded `0.0019171` is not a reference at `1e-10` tolerance. SCSC angular frequency at the first longitudinal mode is `28.95085036855` for unit rigidity, side, and mass per area. SCSC x-compression buckling instead minimizes at longitudinal mode two, with load `75.90992691576` for unit rigidity and side.

## Latest Verified Results & Open Compiler Optimization Opportunities (Active WIP)

- **Pinned CPU 145 medians ([`results.json`](results.json), 5 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean):**
  - **Plate (`w1`, SSSS Navier + 25x25 biaxial buckling):** Alien `-O2` **1.46 ms (`#1` overall)** (beats Rust `2.24 ms` by `1.54x`, C `2.32 ms` by `1.59x`, Node `2.82 ms`, Python `3.19 ms`, Go `3.47 ms`).
  - **Laminate (`w0`, Active WIP vs Rust/C/Node):** Alien `-O2` **5.45 ms** (beats Go `5.63 ms` and Python `15.14 ms`; trails Rust `2.77 ms`, C `3.99 ms`, Node `5.43 ms`). Remaining compiler gap verified in `perf` is list-based stack traversal/validation (`stack-prep`) and `AbdSeal` closure validation across 5,000 short calls.
  - **Fracture (`w2`, Active WIP vs Rust/C):** Alien `-O2` **6.34 ms** (beats Node `7.55 ms`, Python `7.72 ms`, Go `15.59 ms`; trails Rust `5.87 ms` and C `5.89 ms`). Remaining compiler gap verified via `objdump` is runtime CPUID checks around `f64-fma` (`rt_fma_soft_f64` cold call sites) and `bytes-f64-at` double bounds checks inside `gk21-loop-ct`/`gk21-loop-senb`.
