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

- **Pinned CPU 64 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, all compiled arms `med/min <= 1.04` and all 6 arms `<= 1.12`):**
  - **Cotan + curvatures (`cotan_meyer_curvature_10242`, #1 overall):** Alien **2,380 us** (**1.49x** faster than C `3,543 us`, **1.52x** Rust `3,618 us`, **3.36x** Go `8,003 us`, **4.76x** Node `11,325 us`, **7.70x** Python/NumPy `18,326 us`).
  - **Heat geodesics (`heat_2562`, #1 overall):** Alien **3,048 us** (**1.51x** faster than C `4,595 us`, **2.85x** Rust `8,681 us`, **2.95x** Go `9,001 us`, **5.06x** Python/NumPy `15,420 us`, **6.57x** Node `20,024 us`).
  - **Mean curvature flow (`mean_curvature_flow_5x2562`, #1 overall):** Alien **5,034 us** (**1.71x** faster than C `8,611 us`, **2.72x** Rust `13,708 us`, **3.07x** Go `15,474 us`, **6.22x** Python/NumPy `31,289 us`, **8.27x** Node `41,618 us`).
