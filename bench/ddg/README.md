# Discrete differential geometry benchmark

Run from the repository root after building the native tools:

```sh
export PATH="$PWD/build:$PATH"
./bench/ddg/run.aln /path/to/private/scratch 4 7
```

Pass an existing private scratch directory, an available quiet logical CPU, and optionally a round count (default 7). The runner makes a fresh private subdirectory and pins all six programs to the same CPU. It records `uptime` each round, rotates arm order, and times only the second in-process execution after one complete warm-up. Set `DDG_CC`, `DDG_SAN_CC`, `DDG_RUSTC`, `DDG_GO`, `DDG_NODE`, or `DDG_PYTHON` to override a tool. Python requires NumPy; no benchmark tool is required by the library or tests.
[Measured samples and medians](results.json) include the tool versions, quantized checksums, and load at each round boundary.

The three workloads are:

1. Assemble cotangent stiffness and Meyer mixed areas, then compute Gaussian, mean, and principal curvatures on a 10,242-vertex, 20,480-face icosphere.
2. Reconstruct heat-method distance from vertex zero on a 2,562-vertex, 5,120-face icosphere, using Jacobi-PCG for diffusion and pinned Poisson.
3. Take five mean-curvature steps of size `0.0007` on the smaller icosphere, rebuilding stiffness and mass each step and solving all three coordinates.

All arms use identical IEEE-754 fixture coordinates and triangle ordering. The reference implementations assume the generated, valid closed meshes; Alien times the public API with manifold and numeric validation enabled. References use their language's own sparse storage, trig, and vector kernels, not calls into the Alien or C arm. C uses `-O3 -march=native -ffp-contract=off`; Rust uses native `opt-level=3`; Go, Node, and NumPy use their standard execution engines. A separate C run under AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer checks all three workloads but is not timed in the table.

Every sample must match the quantized reference exactly. Geometry reports the total mixed area, stiffness trace, total angle defect, and index-weighted mean and two principal curvature sums. Heat reports the index-weighted distance sum, and flow reports the index-weighted sum of absolute coordinates. The index weight is `1 + i % 17`. Quantization is applied after reduction; the pure unit suite independently verifies raw-bit numerical transcripts across targets.

## Latest Results & Open Compiler Optimization Opportunities

- **Pinned CPU 0 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean):**
  - **Heat geodesics (`heat_2562`, #1 overall):** Alien `4,044 us` (beats C `5,169 us`, Rust `7,345 us`, Go `10,092 us`, Python/NumPy `17,302 us`, Node `23,042 us`).
  - **Mean curvature flow (`mean_curvature_flow_5x2562`, #1 overall):** Alien `5,242 us` (beats C `9,787 us`, Rust `12,190 us`, Go `18,222 us`, Python/NumPy `35,512 us`, Node `45,538 us`).
  - **Cotan + curvatures (`cotan_meyer_curvature_10242`, Active WIP):** Fused straight-line degree-6 fan walk + in-register 7-element sort (`walk-deg6-sort!`), 4-wide bitwise `any-neg-i32?`, and streamlined curvature finiteness checks cut Alien from `4,736 us` to `4,393 us` (beating Go `9,352 us`, Node `13,570 us`, Python/NumPy `20,870 us`, and within 10% of C `3,992 us` / Rust `3,982 us`).
- **Disassembly & `perf` breakdown (`cotan_meyer_curvature_10242`):** Unlike the C and Rust fixtures, Alien's public API validates full 2-manifold topology (`edge-buckets` 8.0%, `pair-edges` 12.1%, `walk-closed-fans` 15.1% = `~1.54 ms`); excluding topology validation, Alien's assembly+curvature kernel runs in `~2.85 ms`. Within `assemble-faces-curv` (37.2%, 4,158 instructions, 1,234 stack ops), register pressure across 12 parameters and 6 inline CSR binary searches remains an active compiler opportunity (better live-range splitting and lower-spill register allocation).
