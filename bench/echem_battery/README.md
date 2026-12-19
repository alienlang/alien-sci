# Electrochemistry benchmark

Run `PATH="$PWD/build:$PATH" ./bench/echem_battery/run.aln /tmp <cpu> [rounds]` from the repository root after building the native Alien tools. Choose a quiet logical CPU from your allowed affinity. The runner does not record machine names or interpreter paths in [`results.json`](results.json). Override discovery with `ECHEM_CC`, `ECHEM_CLANG`, `ECHEM_RUSTC`, `ECHEM_GO`, `ECHEM_NODE`, or `ECHEM_PYTHON` where necessary. The Python interpreter must have NumPy. Clang must have the address, undefined-behavior, and leak sanitizer runtimes.

The six arms use binary64 and the same numerical problems:

- **CNLS:** fit 100 independent noiseless Randles-CPE-Warburg spectra with 60 frequencies each. Spectrum generation is outside the timer. All fits use modulus weighting, the five-coordinate analytic Jacobian, Cholesky on the same damped normal equations, the same seed, and an 80-trial cap.
- **SPM:** advance 20 distinct loads, with 40 radial shells per electrode and 1,000 held-current intervals. Each interval uses the same pre-factored finite-volume Crank-Nicolson solve and affine surface-flux response, quadratic surface reconstruction, synthetic OCVs, symmetric BV, film loss, and thermal update. The trace includes both surface fractions and both volume averages.
- **CV:** solve ten 800-step triangular sweeps, with 128 nodes plus a fixed Dirichlet far boundary. Each sweep uses the same nonuniform mesh, reversible Nernst boundary, pre-factored Crank-Nicolson/Thomas solve and second-order surface gradient.

All arms time the full workload and checksum after a complete untimed warmup. Node additionally warms each kernel with 500 short calls. Python uses NumPy for packed binary64 storage and scalar recurrences for the same Thomas and Cholesky operations. The compiled baselines use platform math; Alien uses its pure numerical modules and checked public entry points. Benchmarks compare those implementations, not instruction-for-instruction math library parity.

The checksums weight every output lane by its position, round it to `1e-5`, and sum modulo `2^32`. The runner rotates arm order, records raw timings and `uptime`, and writes results only if all arms and the Clang C11 `-Wall -Wextra -Werror` ASan/UBSan/LSan build reproduce the pinned checksums. These checksums detect changes to the benchmark fixtures but supplement, rather than replace, the tighter analytical tests.

## Latest Verified Results (`results.json`, CPU 22, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms have `med/min <= 1.050` (max Alien `1.050`), and Alien sweeps **3/3 (`100%`) `#1`** across all six languages (`4.28x` equal-suite geomean vs best native):

- **Randles CNLS (`100 spectra x 60 frequencies`, `#1` overall):** Alien **1.05 ms** (**3.77x** vs Rust `3.97 ms`, **3.87x** vs C `4.07 ms`, **7.16x** vs Node `7.54 ms`, **7.32x** vs Go `7.71 ms`, **607.18x** vs Python/NumPy `639.12 ms`).
- **SPM CN (`20 cells x 40 shells x 1000 steps`, `#1` overall):** Alien **1.91 ms** (**4.55x** vs C `8.70 ms`, **6.08x** vs Go `11.64 ms`, **6.09x** vs Rust `11.65 ms`, **13.00x** vs Node `24.88 ms`, **1,395.70x** vs Python/NumPy `2,671.54 ms`).
- **Planar CV CN (`10 scans x 128 intervals x 800 steps`, `#1` overall):** Alien **0.89 ms** (**4.56x** vs C `4.04 ms`, **5.45x** vs Go `4.83 ms`, **6.14x** vs Rust `5.43 ms`, **6.70x** vs Node `5.93 ms`, **1,343.36x** vs Python/NumPy `1,189.32 ms`).
