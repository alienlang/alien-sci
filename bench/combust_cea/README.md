# Ideal-gas thermochemistry benchmark

[`results.json`](results.json) stores five measured rounds, medians, build flags, versions, and host load. The harness rejects either checksum mismatch before writing results. Each arm uses binary64 throughout and is pinned to one logical CPU. Setup, process startup, and 500 warmup calls per workload are excluded. Timings include checksum computation.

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
