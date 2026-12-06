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
