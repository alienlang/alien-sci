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

The Alien driver writes one little-endian binary64 fixture shared by all arms. The scalar implementations use equivalent force formulas and interaction lists; NumPy batches the same interactions. Floating-point reassociation across language runtimes is allowed, but all force and potential lanes must agree on their quantized digest. The pinned checksums are `2341030168` (BH at scale `1e5`), `196898789` (FMM at scale `100`), and `-156213868673` (final Hamiltonian at scale `1e12`). These are benchmark guards, not a substitute for the exact and convergence oracles in `tests/stdlib/sci/nbody_test.aln`.

## Latest Results

- **Pinned CPU 60 / 8-core `60,68,88,128,142,66,110,3` medians ([`results.json`](results.json), 5 interleaved rounds, GCC 15.2.1, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS; all 19 arms `med/min <= 1.026`):** Alien sweeps **`#1` across all workloads** (`2.98x` equal-suite geomean vs best native):
  - **`bh` (`#1` overall):** Alien **314.93 ms** 1c (**2.86x** vs Rust `899.48 ms`, **3.47x** vs C `1,093.33 ms`, **3.64x** vs Go `1,146.93 ms`, **5.95x** vs Node `1,873.87 ms`, **32.66x** vs Python/NumPy `10,287.01 ms`), and **49.97 ms** 8c (**6.30x** 1c speedup, **18.00x** vs Rust 1c, **21.88x** vs C 1c).
  - **`fmm` (`#1` overall):** Alien **30.26 ms** (**2.21x** vs C `66.99 ms`, **2.73x** vs Rust `82.69 ms`, **4.18x** vs Go `126.61 ms`, **5.64x** vs Node `170.56 ms`, **15.67x** vs Python/NumPy `474.06 ms`).
  - **`yoshida` (`#1` overall):** Alien **37.53 ms** (**4.20x** vs Rust `157.68 ms`, **4.22x** vs C `158.36 ms`, **4.34x** vs Go `163.06 ms`, **6.01x** vs Node `225.65 ms`, **27.05x** vs Python/NumPy `1,015.39 ms`).
