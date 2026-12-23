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

The runner writes [results.json](results.json) only after the signed quantization and unsigned 32-bit checksums agree in all six arms and the Clang C11 `-Wall -Wextra -Werror` ASan/UBSan/LSan run passes on the same fixtures. Timings are not accuracy oracles; the [numerical tests](../../tests/stdlib/sci/semi_tcad_test.aln) cover accuracy separately.

## Latest Verified Results (`results.json`, CPU 66, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

- **3/3 (`100%`) `#1` clean sweep across all six languages (all 18 arms `med/min <= 1.025`, max Alien `1.023`, `6.53x` equal-suite geomean vs best native):**
  - **PN I-V (101 nodes x 25 biases):** Alien **1.46 ms** (**3.40x** vs Rust `4.98 ms`, **3.69x** vs C `5.40 ms`, **6.07x** vs Go `8.89 ms`, **6.76x** vs Node `9.90 ms`, **930.01x** vs Python/NumPy `1,361.83 ms`).
  - **MOSFET I-V (100x100 grid):** Alien **31.97 ms** (**5.26x** vs C `168.02 ms`, **5.49x** vs Rust `175.45 ms`, **9.27x** vs Go `296.32 ms`, **10.67x** vs Node `341.03 ms`, **101.94x** vs Python/NumPy `3,258.69 ms`).
  - **Band statistics (50,000 states):** Alien **11.54 ms** (**15.61x** vs C `180.16 ms`, **18.69x** vs Rust `215.74 ms`, **21.52x** vs Go `248.45 ms`, **29.63x** vs Node `342.00 ms`, **482.13x** vs Python/NumPy `5,565.45 ms`).
