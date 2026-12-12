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

Latest CPU-72 GCC 15.2.1 measurements (`results.json`, C ASan+UBSan+LSan pass, Alien #1 on 3 of 3 workloads):

- **`poisson`:** Alien **26.00 ms** (#1 vs C 31.13 ms, Rust 35.32 ms, Go 48.33 ms, Node 84.09 ms, NumPy 103.18 ms)
- **`elastic`:** Alien **31.98 ms** (#1 vs C 36.64 ms, Rust 41.20 ms, Go 56.85 ms, Node 102.16 ms, NumPy 116.90 ms)
- **`heat`:** Alien **33.04 ms** (#1 vs C 35.58 ms, Rust 47.38 ms, Go 63.68 ms, Node 114.87 ms, NumPy 144.19 ms)
