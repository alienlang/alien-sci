# Electrochemistry benchmark

Run `PATH="$PWD/build:$PATH" ./bench/echem_battery/run.aln /tmp <cpu> [rounds]` from the repository root after building the native Alien tools. Choose a quiet logical CPU from your allowed affinity. The runner does not record machine names or interpreter paths in [`results.json`](results.json). Override discovery with `ECHEM_CC`, `ECHEM_CLANG`, `ECHEM_RUSTC`, `ECHEM_GO`, `ECHEM_NODE`, or `ECHEM_PYTHON` where necessary. The Python interpreter must have NumPy. Clang must have the address, undefined-behavior, and leak sanitizer runtimes.

The six arms use binary64 and the same numerical problems:

- **CNLS:** fit 100 independent noiseless Randles-CPE-Warburg spectra with 60 frequencies each. Spectrum generation is outside the timer. All fits use modulus weighting, the five-coordinate analytic Jacobian, Cholesky on the same damped normal equations, the same seed, and an 80-trial cap.
- **SPM:** advance 20 distinct loads, with 40 radial shells per electrode and 1,000 held-current intervals. Each interval uses the same pre-factored finite-volume Crank-Nicolson solve and affine surface-flux response, quadratic surface reconstruction, synthetic OCVs, symmetric BV, film loss, and thermal update. The trace includes both surface fractions and both volume averages.
- **CV:** solve ten 800-step triangular sweeps, with 128 nodes plus a fixed Dirichlet far boundary. Each sweep uses the same nonuniform mesh, reversible Nernst boundary, pre-factored Crank-Nicolson/Thomas solve and second-order surface gradient.

All arms time the full workload and checksum after a complete untimed warmup. Node additionally warms each kernel with 500 short calls. Python uses NumPy for packed binary64 storage and scalar recurrences for the same Thomas and Cholesky operations. The compiled baselines use platform math; Alien uses its pure numerical modules and checked public entry points. Benchmarks compare those implementations, not instruction-for-instruction math library parity.

The checksums weight every output lane by its position, round it to `1e-5`, and sum modulo `2^32`. The runner rotates arm order, records raw timings and `uptime`, and writes results only if all arms and the Clang C11 `-Wall -Wextra -Werror` ASan/UBSan/LSan build reproduce the pinned checksums. These checksums detect changes to the benchmark fixtures but supplement, rather than replace, the tighter analytical tests.
