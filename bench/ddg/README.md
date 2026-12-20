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

## Latest Verified Results (3/3 #1 Clean Sweep)

- **Pinned CPU 154 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, all 18 arms `med/min <= 1.100`, max Alien `1.028`, `1.39x` equal-suite geomean vs best native):**
  - **Cotan + curvatures (`cotan_meyer_curvature_10242`, #1 overall):** Alien **2,981 us** (**1.19x** faster than C `3,532 us`, **1.23x** Rust `3,677 us`, **2.71x** Go `8,090 us`, **3.97x** Node `11,820 us`, **6.41x** Python/NumPy `19,102 us`).
  - **Heat geodesics (`heat_2562`, #1 overall):** Alien **3,357 us** (**1.38x** faster than C `4,623 us`, **2.55x** Rust `8,573 us`, **2.66x** Go `8,941 us`, **4.58x** Python/NumPy `15,385 us`, **5.97x** Node `20,060 us`).
  - **Mean curvature flow (`mean_curvature_flow_5x2562`, #1 overall):** Alien **5,159 us** (**1.66x** faster than C `8,541 us`, **2.61x** Rust `13,477 us`, **3.04x** Go `15,687 us`, **6.12x** Python/NumPy `31,594 us`, **8.18x** Node `42,204 us`).
