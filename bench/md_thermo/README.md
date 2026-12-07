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
