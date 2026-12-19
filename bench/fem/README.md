# 2D triangular FEM benchmark

Run from the repository root after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU_BASE=0 ./bench/fem/run.aln
```

The runner requires `taskset`, `timeout`, `uptime`, a C compiler with sanitizer support, Rust, Go, Node, and Python with NumPy. Set `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN` or `ALIEN_PYTHON_BIN` to select a specific executable. Select an idle CPU with `ALIEN_BENCH_CPU_BASE`, use `TMPDIR` for build scratch, and set `ALIEN_FEM_ROUNDS` to change the default of five interleaved rounds.

All arms build the mesh and the linear system and run Jacobi PCG. Time is measured inside each process after one untimed warmup, including the grid, matrix and solve but excluding startup, compilation and checksum calculation. Arms rotate order between rounds and run on one pinned CPU. The C arm must pass ASan, UBSan and LSan before measurement.

- **`poisson`:** Unit source on a 120×120 unit-square grid (28,800 triangles, 14,641 scalar DOFs), all four sides fixed to zero.
- **`elastic`:** Plane-stress cantilever on an 80×20 grid over `[0,8] × [-0.5,0.5]` (3,200 triangles, 3,402 displacement DOFs), left clamp and unit downward parabolic traction on the right. Includes cell stress recovery.
- **`heat`:** 50 consistent-mass Crank-Nicolson steps, `dt=0.001`, on a 60×60 unit-square grid. Zero source and boundary data, initial field `x(1-x)y(1-y)`.

Every arm uses the same diagonalized rectangular cells, P1 trial space, and zero-value symmetric elimination. The C, Rust and Go arms and Node exploit the structured grid to build CSR directly; NumPy uses vectorized fixed-width sparse rows. These references integrate the constant-coefficient P1 element forms analytically. Alien uses its general validated mesh and COO path with factored P1 diffusion quadrature and exact P1 mass and elastic stiffness. This is a comparison of complete implementations, not a language-only comparison of identical kernels.

The PCG recurrence target is `1e-10` relative to the right-hand side in all arms. The runner checks the recomputed true Poisson residual against the same target, plus explicit true residual bounds for the other workloads. It requires exact cross-arm agreement of six quantized reductions: mean, index-weighted mean, and mean square for the nodal field and, in elasticity, the recovered stresses. These are rounded to `1e-5` and are not bit-for-bit solution comparisons. The FEM regression suite checks unrounded solution hashes across compiler/runtime modes.

## Current Results

Latest CPU-77 GCC 15.2.1 measurements (`results.json`, 7 rounds, Clang 21.1.0 C ASan+UBSan+LSan pass, Alien `#1` on 3 of 3 workloads):

- **`poisson` (`#1` overall):** Alien **12.84 ms** (**2.45x** C `31.46 ms`, **2.81x** Rust `36.06 ms`, **3.81x** Go `48.94 ms`, **6.74x** Node `86.48 ms`, **8.82x** NumPy `113.28 ms`)
- **`elastic` (`#1` overall):** Alien **13.36 ms** (**2.79x** C `37.27 ms`, **3.11x** Rust `41.59 ms`, **4.31x** Go `57.55 ms`, **7.61x** Node `101.71 ms`, **8.81x** NumPy `117.63 ms`)
- **`heat` (`#1` overall):** Alien **14.38 ms** (**2.45x** C `35.23 ms`, **3.28x** Rust `47.15 ms`, **4.48x** Go `64.40 ms`, **8.08x** Node `116.19 ms`, **10.16x** NumPy `146.10 ms`)
