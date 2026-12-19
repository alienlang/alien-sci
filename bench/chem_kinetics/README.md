# Computational chemistry benchmark

Run from the repository root after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/chem_kinetics/run.aln /tmp 0 5
```

Choose a CPU in the current affinity mask. The runner creates a unique scratch directory under the supplied parent, pins every arm to the same CPU, records `uptime`, and rotates arm order. It accepts `CHEM_CC`, `CHEM_CLANG`, `CHEM_RUSTC`, `CHEM_GO`, `CHEM_NODE`, and `CHEM_PYTHON` overrides. The Python interpreter must have NumPy. The result contains raw nanoseconds as well as medians. See [`results.json`](results.json).

## Workloads

- **Equilibrium:** 500 pressure and temperature states for CO, H2O, CO2, H2, CH4, O2, N2 and NH3. The synthetic standard chemical potentials vary with temperature. Each arm solves the same damped log-mole KKT system with the same residual tolerance and pivoted dense solve, then returns all eight mole amounts per state.
- **Rates and Jacobian:** 5,000 states of a 12-species, 24-reaction model with elementary uni- and bimolecular channels, integer rate orders and a mix of irreversible and thermodynamically reversed Arrhenius rates. Each arm returns all progress rates, all production rates and all 144 Jacobian entries.
- **Implicit reactor:** 50 trajectories, alternating reversible water-gas shift and the stiff Robertson system. The comparison uses 56 shared Rosenbrock-Euler steps per trajectory, solving `(I - hJ) d = h f` and updating `x += d`. The geometric step schedule is fixed so the six arms do identical step counts. The library's adaptive BDF integrator is validated separately by the [numerical oracles](../../tests/chem_kinetics_test.aln); these timings do not measure BDF.

The runner excludes compilation, startup, warm-up and checksums from workload timings. V8 runs 512 warm-ups per workload and uses Number/Float64Array arithmetic, with `Math.imul` for the 32-bit checksum. The C arm uses `-O3 -march=native -ffp-contract=fast`, Rust uses `opt-level=3` and `target-cpu=native`, and Go uses `GOAMD64=v3`. NumPy uses one BLAS thread. Checksums cover every output lane rounded to `1e-5` and must agree with the pinned values in all six arms. The same fixture also runs as a C11 `-Wall -Wextra -Werror` build under Clang ASan, UBSan and LSan before any timings are published.

## Latest Verified Results (`results.json`, CPU 16, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.053`, exact 6-language checksum parity (`43884699`, `2212941584`, `304142118`), `2.76x` equal-suite geomean vs best native (`2/3 #1` + 1 Active WIP vs GCC 15.2.1):

- **Rates and Jacobian (`#1` overall):** Alien **4.36 ms** (**6.47x** vs C `28.20 ms`, **8.45x** vs Rust `36.81 ms`, **13.34x** vs Go `58.13 ms`, **25.43x** vs Node `110.82 ms`, **1,118.69x** vs Python/NumPy `4,875.69 ms`).
- **Implicit reactor (`#1` overall):** Alien **0.094 ms** (**3.72x** vs C `0.350 ms`, **5.82x** vs Rust `0.548 ms`, **7.80x** vs Go `0.735 ms`, **12.53x** vs Node `1.181 ms`, **996.86x** vs Python/NumPy `93.956 ms`).
- **Equilibrium (Active WIP vs GCC 15.2.1):** Alien **2.98 ms** beats Rust `4.69 ms` (**1.57x**), Go `6.84 ms` (**2.29x**), Node `18.73 ms` (**6.28x**), and Python/NumPy `160.99 ms` (**53.97x**), while trailing GCC 15.2.1 `2.60 ms` (`0.87x`, `+14.6%`; Active WIP).
