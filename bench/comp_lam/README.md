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

- **Plate (`w1`, SSSS Navier + 25x25 biaxial buckling):** Alien `-O2` **1.52 ms (`#1` overall)** (beats Rust 2.26 ms, C 2.30 ms, Node 2.87 ms, Go 3.58 ms, Python 3.69 ms; CPU 32, [`results.json`](results.json)).
- **Laminate (`w0`, Active WIP vs Rust/C/Node/Go):** Alien `-O2` **6.17 ms** (down from 6.49 ms via inline `with-sincos-fast` eliminating 40,000 boxed `(values f64 f64)` returns, call-free `__pwf` `integrate-sym-fast`, and direct-result `factors-membrane-sym`; trails Rust 2.73 ms, C 3.92 ms, Node 5.53 ms, Go 5.80 ms). Remaining compiler gap verified in `perf` is list-based stack traversal/validation (`stack-prep` with raw `at` forgery checks before typed field access) and `AbdSeal` closure validation across 5,000 short calls; escape-analyzed struct/record unboxing and list-to-slice specialization are Active WIP.
- **Fracture (`w2`, Active WIP vs C/Rust):** Alien `-O2` **6.37 ms** (within 1.10x of C 5.80 ms and 1.08x of Rust 5.92 ms; beats Node 8.18 ms, Python 9.64 ms, Go 15.60 ms).
