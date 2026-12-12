# Hierarchical N-body benchmark

From the repository root, build the native compiler and tools with `make -j4 compiler tools`, put `build/` on `PATH`, and run:

```sh
./bench/nbody/run.aln --out-json bench/nbody/results.json /tmp 0 0-7 3
```

Choose eight distinct physical cores allowed by your CPU affinity. The first CPU argument pins all six serial arms to the same logical CPU. The second list pins the additional eight-strip Alien measurement. The runner rotates the starting arm, reports `uptime` before and after each round, and measures solver work inside each process, excluding fixture I/O and checksums. V8 warms its numerical kernels before measurement. NumPy and Go run with one numerical worker. Checked-in pinned measurements live in [`results.json`](results.json).

Override compiler/interpreter paths with `NBODY_CC`/`ALIEN_CC`/`ALIEN_GCC`, `NBODY_SAN_CC`/`ALIEN_SANITIZER_CC`, `NBODY_RUSTC`/`ALIEN_RUSTC`, `NBODY_GO`/`ALIEN_GO`, `NBODY_NODE`/`ALIEN_NODE_BIN`, `NBODY_PYTHON`/`ALIEN_PYTHON_BIN`, and `ALIEN_OUT_JSON`. The sanitizer compiler must support ASan, UBSan and LSan; the Python interpreter must provide NumPy. A missing tool or checksum mismatch invalidates the comparison.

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

## Latest Results

- **Pinned medians ([`results.json`](results.json)):** Alien ranks #1 on all three workloads: `bh` (`926.00 ms` 1c / `213.88 ms` 8c vs Rust `991.68 ms`, C `1227.53 ms`), `fmm` (`75.25 ms` vs C `78.89 ms`, Rust `98.38 ms`), and `yoshida` (`89.33 ms` vs Rust `160.02 ms`, C `162.02 ms`).
