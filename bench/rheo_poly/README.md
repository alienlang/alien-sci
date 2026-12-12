# Polymer rheology benchmark

Run from the repository root with `build/` on `PATH`:

```sh
./bench/rheo_poly/run.aln <existing-scratch-directory> <logical-cpu> [rounds] [output-json]
```

The defaults are five rotated rounds and `bench/rheo_poly/results.json`. The runner needs GCC, Clang with sanitizer libraries, Rust, Go, Node, and Python with NumPy. Override the corresponding executable with `RHEO_CC`, `RHEO_CLANG`, `RHEO_RUSTC`, `RHEO_GO`, `RHEO_NODE`, or `RHEO_PYTHON`. It measures the actual Node and Python interpreters, not launch wrappers. Each sample is pinned to the same logical CPU and runs after 640 untimed calls per workload. Results contain raw times, medians, versions, and uptime before and after each round.

- **Chain:** 50,000 safeguarded FJC inverses and paired continuum Rouse and Doi-Edwards SAOS evaluations, 128 modes in each spectrum. The Doi-Edwards benchmark intentionally uses the finite-modal API, not the faster closed-form infinite transform.
- **Flow:** 10,000 pressure-to-flux-to-pressure evaluations, alternating Carreau-Yasuda and Herschel-Bulkley. The smooth arm uses the same safeguarded wall-stress solve and adaptive 8-point Gauss-Legendre integration; the yielding arm uses the closed-form integral. Every arm uses the same geometry and analytic pressure-solver derivative.
- **Startup:** 500 trajectories of 200 fixed RK4 steps, interleaving Giesekus/FENE-P and shear/uniaxial extension. Every stage is checked against the physical conformation domain. The fixed-step entry points isolate kernel cost from the adaptive controller used by the main library API.

The Alien arm invokes the checked public library paths; the foreign arms specialize the same numerical methods to these input families. Scalar binary64 kernels retain the same ordered reductions. Node reuses small `Float64Array` workspaces without `BigInt`; Go passes only small fixed-size records; Python uses NumPy for quantization, not a different vectorized integrator. The runner checks each workload's quantized weighted sum in every sample and runs the complete C baseline under Clang C11 with `-Wall -Wextra -Werror` and ASan, UBSan, and LSan before writing a result. The benchmark compares execution time for these fixtures, not general rheology throughput or accuracy.

## Open Compiler Optimization Opportunities (Active WIP)

- **Chain (`34.99 ms` vs C `41.39 ms`, Rust `76.46 ms`) and Startup (`4.57 ms` vs Rust `4.94 ms`, C `8.84 ms`)**: Alien ranks #1 across all six arms.
- **Flow (`27.95 ms` vs Rust `11.99 ms`; faster than C `31.53 ms` and Go `33.87 ms`)**: Alien beats GCC 15.2.1 on the matched adaptive 8-point Gauss-Legendre quadrature (with zero-Wall `dp-root` and `gauss-cy25-k2` on geometric knee panels), while disassembly of `baseline.rs` confirms Rust gains roughly 2.3x from LLVM SLP auto-vectorization of the eight straight-line GL8 nodes into 4-wide AVX2 `vsqrtpd %ymm` / `vdivpd %ymm`. Adding straight-line 4-wide `f64` SLP auto-vectorization in AIR-L is Active WIP.
