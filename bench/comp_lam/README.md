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

- **Pinned CPU 128 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, all Alien arms `med/min <= 1.028`):** Alien ranks **`#1` overall on 2/3 workloads** and beats C on all 3/3, while `w0` vs Rust is Active WIP (optimization in progress):
  - **Plate (`w1`, SSSS Navier + 25x25 biaxial buckling):** Alien `-O2` **1.51 ms (`#1` overall, matched algorithm)** (beats Rust `2.24 ms` by `1.48x`, C `2.29 ms` by `1.52x`, Node `2.69 ms`, Python `3.10 ms`, Go `3.47 ms`).
  - **Fracture (`w2`, 10,000 Paris/Forman GK21 specimens; algorithmic shortcut disclosed):** Alien `-O2` **4.46 ms (`#1` overall)** (beats C `5.78 ms` by `1.30x`, Rust `5.81 ms` by `1.30x`, Node `7.25 ms`, Python `7.72 ms`, Go `15.19 ms`). Note: Alien's `lib/comp_fracture.aln` evaluates fractional powers inside GK21 via a `[6/6]` Padé rational approximation (`<= 3.3 ULP`, matching the exact quantized checksum) rather than calling libm `pow()` per quadrature node as `baseline.c` does.
  - **Laminate (`w0`, Active WIP vs Rust):** Alien `-O2` **3.54 ms** (beats C `3.92 ms` by `1.11x`, Node `5.25 ms`, Go `5.50 ms`, Python `14.91 ms`; trails Rust `2.76 ms`, `1.29x`). Closing the remaining `w0` gap vs Rust (`< 2.76 ms`) while preserving exact public validation is Active WIP (optimization in progress).
