# Hierarchical N-body benchmark

From the repository root, build the native compiler and tools with `make -j4 compiler tools`, put `build/` on `PATH`, and run:

```sh
./bench/nbody/run.aln /tmp 0 0-7 3
```

Choose eight distinct physical cores allowed by your CPU affinity. The first CPU argument pins all six serial arms to the same logical CPU. The second list pins the additional eight-strip Alien measurement. The runner rotates the starting arm, reports `uptime` before and after each round, and measures solver work inside each process, excluding fixture I/O and checksums. V8 warms its numerical kernels before measurement. NumPy and Go run with one numerical worker.

Override compiler/interpreter paths with `NBODY_CC`, `NBODY_SAN_CC`, `NBODY_RUSTC`, `NBODY_GO`, `NBODY_NODE`, and `NBODY_PYTHON`. The sanitizer compiler must support ASan, UBSan and LSan; the Python interpreter must provide NumPy. A missing tool or checksum mismatch invalidates the comparison.

- **Barnes-Hut:**
  - **Input:** 16,384 seeded Plummer bodies
  - **Timed work:** Tight octree build, COM multipoles, and accelerations/potentials at `theta=0.5`, `eps=0.02`
- **FMM:**
  - **Input:** 8,192 seeded signed charges
  - **Timed work:** Order-10 complex expansions, P2P near field, and all potentials/field components
- **Yoshida:**
  - **Input:** 128 seeded Plummer bodies
  - **Timed work:** 500 fixed steps with the direct Plummer field, `dt=0.001`, `eps=0.02`

The Alien driver writes one little-endian binary64 fixture shared by all arms. The scalar implementations use equivalent force formulas and interaction lists; NumPy batches the same interactions. Floating-point reassociation across language runtimes is allowed, but all force and potential lanes must agree on their quantized digest. The pinned checksums are `2341030168` (BH at scale `1e5`), `196898789` (FMM at scale `100`), and `-156213868673` (final Hamiltonian at scale `1e12`). These are benchmark guards, not a substitute for the exact and convergence oracles in `tests/nbody_test.aln`.
