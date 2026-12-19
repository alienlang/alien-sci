# Molecular dynamics and cubic EOS benchmark

Run from the repository root after `make compiler tools`. Pass a writable scratch
parent, an available CPU ID, and optionally the number of rounds (default 5):

```sh
PATH="$PWD/build:$PATH" ./bench/md_thermo/run.aln /tmp 0 5
```

The runner builds Alien `-O2`, C (`-O3 -march=native -ffp-contract=fast`),
Rust (`opt-level=3`, `target-cpu=native`), and Go (`GOAMD64=v3`). Node runs with
`Number`, `Int32Array`, and `Float64Array`, and warms the force kernel and flash
at least 500 times before timing. Python uses NumPy for fixture decoding and
Python scalar loops for the same kernels. `MD_CC`, `MD_CLANG`, `MD_RUSTC`,
`MD_GO`, `MD_NODE`, and `MD_PYTHON` select alternate executables. A Clang build
with AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer is mandatory.
Use a quiet machine; the runner pins all arms to the same core, rotates the
order each round, and records host load from `uptime` before and after.

- **NVE:** 500 atoms in a 5 x 5 x 5 FCC lattice, 100 velocity Verlet steps.
- **NVT:** the same initial state, 80 BAOAB steps, with identical Park-Miller
  uniforms, Box-Muller normals, and OU coefficients in all arms.
- **Flash:** 2,000 PR PT states for a six-component hydrocarbon feed, using
  Wilson seeding, tangent-plane probes, safeguarded Newton Rachford-Rice, and
  fugacity substitution. Trial and daughter roots minimize Gibbs energy, and
  a split must lower the feed Gibbs energy. The chosen states have nontrivial
  Wilson brackets.

All six read the same binary64 fixture. The five fixed-width references follow
the same linked-cell traversal, compensated energy/virial accumulation, force
refresh, and phase iteration as Alien on this fixture. They specialize the box,
atom count, mixture width, and force field; Alien calls the checked general APIs.
The timed regions include solver execution and diagnostics, not startup, fixture
creation, warm-up, or checksums. This is a comparison of these implementations,
not a speed claim against LAMMPS, OpenMM, or CoolProp.

All arms must exactly match the three unsigned 32-bit quantized digests in
[`results.json`](results.json). They cover the final positions, velocities,
forces, energy/virial and trajectory diagnostics, plus both phase compositions,
compressibility factors, molar departures, and vapor fraction for every flash.
The result file records all raw samples and medians in nanoseconds.

## Verified Results (`results.json`, CPU 136, 7 Rounds, 3/3 `#1`)

Pinned logical CPU `136`, 7 interleaved rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=fast`, Clang 21.1.0 C11 ASan+UBSan+LSan PASS, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 (all 18 arms `med/min <= 1.031`, max Alien `1.019`):

- **`nve` (`#1` overall):** Alien **`32.44 ms`** vs C `44.74 ms` (**1.38x**), Rust `50.08 ms` (**1.54x**), Go `73.93 ms` (**2.28x**), Node `149.92 ms` (**4.62x**), Python/NumPy `4,042.83 ms` (**124.6x**).
- **`baoab` (`#1` overall):** Alien **`31.32 ms`** vs C `40.53 ms` (**1.29x**), Rust `43.71 ms` (**1.40x**), Go `63.11 ms` (**2.01x**), Node `126.03 ms` (**4.02x**), Python/NumPy `3,270.29 ms` (**104.4x**).
- **`flash` (`#1` overall):** Alien **`13.10 ms`** vs C `13.78 ms` (**1.05x**), Rust `15.26 ms` (**1.17x**), Go `19.04 ms` (**1.45x**), Node `45.91 ms` (**3.51x**), Python/NumPy `622.29 ms` (**47.5x**).
