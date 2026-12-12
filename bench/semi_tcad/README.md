# Semiconductor TCAD benchmark

The Alien arm calls the public solvers in the [library package catalog](../../lib/README.md). The C11, Rust, Go, JavaScript, and Python/NumPy arms specialize the same scalar algorithms to the benchmark fixtures. They use the same stopping criteria, SG stencil and band pivot width, Fermi panels and safeguarded inverses, and MOS quadrature nodes. The Python arm uses NumPy-backed packed buffers; it does not substitute a different vectorized solver.

- **PN I-V:** 101 uniform nodes on a 2 μm silicon diode with symmetric `1e16 cm^-3` doping, neutral contacts, and midgap SRH. Sweep 25 biases from `-0.24` to `+0.24 V`. Hash the 25 mean current densities, quantized at `1e-8 A/cm²`.
- **MOSFET I-V:** a 100 × 100 grid from `Vgs = -0.29 + 0.0173 i` and `Vds = 0.0123 j`, zero through strong inversion and pinch-off. Integrate the regularized Brews sheet directly in channel potential using 16-point Gauss-Legendre panels with an eight-thermal-volt maximum width. Hash drain currents quantized at `1e-10 A`.
- **Band statistics:** 50,000 states spanning dilute through degenerate Fermi statistics. Compute the normalized half-order integral, its inverse, and the complete-ionization equilibrium chemical potential of compensated silicon. Hash `ln(F)`, recovered reduced chemical potential, and equilibrium energy, quantized at `1e-5`, `1e-5`, and `1e-6 eV`, respectively.

Run from the repository root with the native tools built:

```sh
PATH="$PWD/build:$PATH" ./bench/semi_tcad/run.aln /tmp 0 5
```

Replace `0` with a quiet logical CPU inside the process affinity mask. `SEMI_CC`, `SEMI_CLANG`, `SEMI_RUSTC`, `SEMI_GO`, `SEMI_NODE`, and `SEMI_PYTHON` override tool discovery. Python must provide NumPy. The driver pins all arms to the same CPU, rotates arm order, and records uptime before and after each round. Measurements exclude startup and Node's in-process warmup; Node runs at least 600 warmup calls for each of the MOS and band-state scalar kernels and four complete diode sweeps. C is compiled with `-O3 -march=native -ffp-contract=fast`, Rust with `-C opt-level=3 -C target-cpu=native`, Go with `GOAMD64=v3`, and Alien with `-O2 --strict-types`.

The runner writes [results.json](results.json) only after the signed quantization and unsigned 32-bit checksums agree in all six arms and the Clang C11 `-Wall -Wextra -Werror` ASan/UBSan/LSan run passes on the same fixtures. Timings are not accuracy oracles; the [numerical tests](../../tests/semi_tcad_test.aln) cover accuracy separately.

## Open Compiler Optimization Opportunities

- **PN I-V (`6.95 ms` vs Rust `4.97 ms`, C `5.41 ms`, Active WIP)**: MOSFET (`114.75 ms`) and band statistics (`149.03 ms`) rank `#1`. In `lib/semi_dd.aln`, moving `!f64-vec` to param 0 in `node-loop-u`/`face-defect-loop`/`assemble`/`back-loop`, branchless `all-fin?`, and reusing Newton scratch buffers cut heap allocations by 78% (385 -> 136 GCs across 50 sweeps) while preserving 100% bit-exact FMA Newton convergence on ill-conditioned asymmetric diodes (`n=11, NA=1e18, ND=1e16`). Closing the remaining gap to Rust and GCC is a compiler opportunity: hardware FMA3 lowering without per-op CPUID memory checks/cold soft-FMA blocks (currently expanding `step-fast` to ~9,400 insns) plus inter-procedural bounds-check elimination on affine band strides (`17*j + d`).
