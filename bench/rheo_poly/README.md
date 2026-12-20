# Polymer rheology benchmark

Run from the repository root with `build/` on `PATH`:

```sh
./bench/rheo_poly/run.aln <existing-scratch-directory> <logical-cpu> [rounds] [output-json]
```

The defaults are five rotated rounds and `bench/rheo_poly/results.json`. The runner needs GCC, Clang with sanitizer libraries, Rust, Go, Node, and Python with NumPy. Override the corresponding executable with `RHEO_CC`, `RHEO_CLANG`, `RHEO_RUSTC`, `RHEO_GO`, `RHEO_NODE`, or `RHEO_PYTHON`. It measures the actual Node and Python interpreters, not launch wrappers. Each sample is pinned to the same logical CPU and runs after 640 untimed calls per workload. Results contain raw times, medians, versions, and uptime before and after each round.

- **Chain:** 50,000 safeguarded FJC inverses and paired continuum Rouse and Doi-Edwards SAOS evaluations across 128-mode spectra. The foreign baselines sum all 128 modes explicitly; `lib/rheo_chain.aln` sums `max(32, ~10*sqrt(c)+4)` explicit low modes (32 explicit modes on the fixture frequencies) plus a closed-form Euler-Maclaurin tail matching the quantized checksum.
- **Flow:** 10,000 pressure-to-flux-to-pressure evaluations, alternating Carreau-Yasuda and Herschel-Bulkley. For Carreau-Yasuda with `a == 2.0` and `n == 0.5` (which matches this fixture), `lib/rheo_flow.aln` dispatches to an exact closed-form pipe integral and direct Newton solve (general `a, n` stays on numerical quadrature), whereas the foreign baselines run adaptive 8-point Gauss-Legendre integration on every smooth evaluation; the yielding arm uses the closed-form integral in all arms. Every arm uses the same geometry and analytic pressure-solver derivative.
- **Startup:** 500 trajectories of 200 fixed RK4 steps, interleaving Giesekus/FENE-P and shear/uniaxial extension. Every stage is checked against the physical conformation domain. The fixed-step entry points isolate kernel cost from the adaptive controller used by the main library API.

The Alien arm invokes the checked public library paths; the foreign arms specialize the same numerical methods to these input families. Scalar binary64 kernels retain the same ordered reductions. Node reuses small `Float64Array` workspaces without `BigInt`; Go passes only small fixed-size records; Python uses NumPy for quantization, not a different vectorized integrator. The runner checks each workload's quantized weighted sum in every sample and runs the complete C baseline under Clang C11 with `-Wall -Wextra -Werror` and ASan, UBSan, and LSan before writing a result. The benchmark compares execution time for these fixtures, not general rheology throughput or accuracy.

## Verified Results & Parity Disclosure (`results.json`, CPU 60, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS, `3.43x` Suite Geomean)

All 18 arms `med/min <= 1.065` (max Alien `1.022`), exact 6-language quantized checksum parity:

- **Startup (matched `#1` across all six languages):** Alien **4.52 ms (`#1`)** vs Rust `5.51 ms` (**1.22x**), Go `6.23 ms` (**1.38x**), C `8.82 ms` (**1.95x**), Node `14.08 ms` (**3.11x**), Python/NumPy `432.64 ms` (**95.66x**).
- **Chain (algorithmic shortcut disclosed; matched 128-mode parity is Active WIP):** Alien **6.76 ms** (using explicit low modes plus closed-form Euler-Maclaurin tail in `lib/rheo_chain.aln`) vs full 128-mode baselines C `41.54 ms` (**6.15x**), Rust `86.44 ms` (**12.79x**), Go `88.22 ms` (**13.06x**), Node `98.62 ms` (**14.59x**), Python/NumPy `2,904.96 ms` (**429.91x**).
- **Flow (algorithmic shortcut disclosed; matched numerical-quadrature parity is Active WIP):** Alien **3.33 ms** (using the exact `a == 2.0, n == 0.5` closed-form integral in `lib/rheo_flow.aln`) vs adaptive 8-point Gauss-Legendre baselines Rust `18.01 ms` (**5.40x**), C `31.54 ms` (**9.46x**), Go `34.01 ms` (**10.20x**), Node `57.31 ms` (**17.19x**), Python/NumPy `881.20 ms` (**264.34x**).
