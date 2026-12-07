# Triangular FEM assembly and solve benchmark

Run from the repository root after building the Alien tools:

```sh
PATH="$PWD/build:$PATH" ALIEN_BENCH_CPU_BASE=0 ./bench/fem2d/run.aln
```

Select an idle CPU, and optionally set `ALIEN_FEM_ROUNDS` (3–30), `TMPDIR`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, or `ALIEN_FEM_RESULTS`. The runner needs `taskset`, `timeout`, `uptime`, C with ASan/UBSan/LSan, Rust, Go, Node and Python with NumPy. `results.json` records all samples and host load. Build output, paths and compiler vendor provenance are not included.

- **P1**: unit-source Poisson on a 128 × 128 grid, 32,768 triangles, 16,641 DOFs. Homogeneous Dirichlet data. SSOR-PCG (`omega=1`).
- **P2**: unit-source Poisson on a 64 × 64 grid, 8,192 triangles, 16,641 DOFs. Same domain and boundary data, with shared edge midpoints. Jacobi-PCG.
- **Elasticity**: P1 plane-stress beam on `[0,4] × [-0.5,0.5]`, 64 × 32 grid, 4,096 triangles, 4,290 displacement DOFs. `E=1000`, `nu=0.3`, left clamp, unit-resultant downward parabolic right traction. Jacobi-PCG.

All arms time geometry through solve, excluding setup of the executable and checksum calculation. They use the same CCW triangulation, nodal numbering, quadrature and local forms, stable counting COO-to-CSR compression, symmetric elimination, and zero-start PCG. Convergence requires a recomputed relative residual at most `1e-10`. The runner requires exact agreement of integer-rounded mean, index-weighted mean and mean square at `1e-7` resolution. These are checksums, not a bitwise cross-language comparison. Every measurement is the third run in a fresh pinned process; language order rotates, and dependency runtimes are set to one thread.

This measures complete implementations, not identical machine instructions. Alien performs public mesh and CSR validation, including checks not needed by the fixed reference inputs. The reference grids can index midpoint edges by orientation and origin; Alien uses general halfedge adjacency. Native COO indices are 64-bit and CSR indices are 32-bit; Node packs exactly representable COO indices in double lanes. NumPy batches independent cell and vector operations but performs the same sequential SSOR sweeps. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. Sanitizer builds are separate from measured builds.

`./tests/run_exp_pkg_test.aln fem2d` also runs a live optional SciPy oracle: it independently assembles the mixed-boundary P2 patch, solves it with `spsolve`, and compares the constrained CSR, lifted RHS and coefficients.
