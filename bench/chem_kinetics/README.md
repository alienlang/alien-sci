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

## Latest Verified Results (`results.json`, CPU 70, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.060` (max Alien `1.029`), exact 6-language checksum parity (`43884699`, `2212941584`, `304142118`), `2.77x` equal-suite geomean vs best native (`2/3 #1` + 1 Active WIP vs GCC 15.2.1):

- **Rates and Jacobian (`#1` overall):** Alien **4.28 ms** (**6.61x** vs C `28.28 ms`, **8.69x** vs Rust `37.18 ms`, **13.46x** vs Go `57.63 ms`, **25.68x** vs Node `109.91 ms`, **1,143.07x** vs Python/NumPy `4,892.92 ms`).
- **Implicit reactor (`#1` overall):** Alien **0.096 ms** (**3.61x** vs C `0.348 ms`, **5.86x** vs Rust `0.564 ms`, **7.64x** vs Go `0.736 ms`, **12.18x** vs Node `1.174 ms`, **982.59x** vs Python/NumPy `94.699 ms`).
- **Equilibrium (Active WIP vs GCC 15.2.1):** Alien **2.95 ms** beats Rust `4.67 ms` (**1.59x**), Go `6.69 ms` (**2.27x**), Node `18.87 ms` (**6.41x**), and Python/NumPy `159.88 ms` (**54.27x**), while trailing GCC 15.2.1 `2.63 ms` (`0.89x`, `+12.0%`; Active WIP).
