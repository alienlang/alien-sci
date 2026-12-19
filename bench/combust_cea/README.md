# Ideal-gas thermochemistry benchmark

[`results.json`](results.json) stores seven measured rounds, medians, build flags, versions, and host load. The harness rejects either checksum mismatch before writing results. Each arm uses binary64 throughout and is pinned to one logical CPU. Setup, process startup, and 500 warmup calls per workload are excluded. Timings include checksum computation.

1. **NASA-7 mixture plus enthalpy inversion**, 25,000 states. Varies temperature from 300 to 4,999 K, pressure, and the dominant species. Every arm uses the same coefficient-weighted NASA-7 polynomials, ideal mixing, and a bracketed Newton inverse with the low range tried first.
2. **Adiabatic HP equilibrium**, 2,000 states. Varies fuel (`CH4`, `H2`, `C3H8`), equivalence ratio, inlet temperature, and pressure with air modeled as `O2 + 3.76 N2`. All arms use the same reduced ideal-gas product set. They eliminate three element balances, solve the oxygen balance with safeguarded Newton, rescale to the requested pressure, and solve the enthalpy balance with Illinois regula falsi.

Both sums include the observables quantized at `1e-3` in the benchmark's checksum units. The reference C, Rust, Go, Node, and Python ports read [`coeffs.txt`](coeffs.txt), the GRI-Mech 3.0 data in the library's species order. Python uses NumPy for loading, not for vectorizing the timed scalar algorithm. Node uses binary64 numbers and safe-integer checksums. Clang's C11 build runs the full fixture set under ASan, UBSan, and LSan with `-Wall -Wextra -Werror` before timing.

From the repository root, after `make -j4 compiler tools`:

```sh
export PATH="$PWD/build:$PATH"
scratch=$(mktemp -d)
./bench/combust_cea/run.aln "$scratch" 0 5
```

Replace `0` with an available, idle CPU. Tool overrides are `COMBUST_CC`, `COMBUST_CLANG`, `COMBUST_RUSTC`, `COMBUST_GO`, `COMBUST_NODE`, and `COMBUST_PYTHON`. These workloads cover equilibrium states only, not reactive-flow dynamics.

## Latest Verified Results (`results.json`, CPU 38, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 12 arms `med/min <= 1.031` (max Alien `1.027`), exact 6-language checksum parity (`95898837226`, `4558851072`), `6.03x` equal-suite geomean vs best native (`2/2 #1` clean sweep):

- **NASA-7 mixture + enthalpy inversion (`w0`, 25,000 states, `#1` overall):** Alien **6.07 ms** (**1.32x** vs Rust `8.04 ms`, **1.91x** C `11.60 ms`, **2.09x** Go `12.70 ms`, **6.86x** Node `41.70 ms`, **87.63x** Python/NumPy `532.28 ms`).
- **Adiabatic HP equilibrium (`w1`, 2,000 states, `#1` overall):** Alien **3.06 ms** (**27.45x** vs C `84.06 ms`, **27.56x** Rust `84.39 ms`, **54.79x** Go `167.78 ms`, **71.98x** Node `220.39 ms`, **735.11x** Python/NumPy `2,250.95 ms`).
