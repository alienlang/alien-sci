# SPH and XPBD benchmark

Run from the repository root with the Alien tools built and a CPU index allowed by `taskset`:

```sh
PATH="$PWD/build:$PATH" ./bench/sph_xpbd/run.aln "$(mktemp -d)" 0 3
```

The runner uses GCC, Clang with sanitizer runtimes, Rust, Go, Node, and Python with NumPy. Override discovery with `SPH_CC`, `SPH_SAN_CC`, `SPH_RUSTC`, `SPH_GO`, `SPH_NODE`, and `SPH_PYTHON`. It emits a shared little-endian binary64 fixture and compiles four native-width arms from the same scalar reference, which also runs directly over NumPy-backed buffers. The Alien arm calls the public APIs. No arm calls another language to solve a workload. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, Go uses `GOAMD64=v3`, and Node warms each workload with 512 short calls and two full runs. Process startup, fixture loading, warmup and checksum computation are outside the timing intervals.

- **WCSPH:** 1,024 XY particles, 40 symplectic Euler steps. The column falls under gravity into a box. Counting-sort spatial hashing, Poly6 density, Tait EOS, the central Spiky force and central viscosity are active.
- **PBF:** the same 1,024-particle input, 30 steps with four Jacobi projection passes each. The box, tensile correction and XSPH are active. The free-space rigid correction and optional vorticity are not timed in this fixture.
- **XPBD:** 576 XYZ cloth particles, 60 outer steps with four substeps. Two corner pins, 1,651 edge constraints, 1,541 signed dihedrals, and a contact plane. The edge set comprises horizontal/vertical edges, one diagonal per square, and 18 secondary diagonal braces. The solver processes all 3,192 constraints in the same serialized order.

Every sample must agree with the pinned 32-bit FNV-1a checksums over all positions and velocities, quantized to `1e-6`. The runner also requires a warning-clean Clang C11 build plus a complete ASan/UBSan/LSan run with the same checksums. [results.json](results.json) has the three median solver timings per language, raw samples, fixture hash and observed load averages. This comparison measures throughput, not a CFL recommendation or a guarantee of general scene stability.

## Verified Results (`results.json`, CPU 84, 7 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms have `med/min <= 1.021` (max Alien `1.018`), and Alien sweeps **3/3 (`100%`) `#1`** (`2.62x` equal-suite geomean vs best native):

- **`wcsph_xy_1024_40` (`#1` overall):** Alien **9.74 ms** (**2.57x** vs C `25.07 ms`, **2.72x** vs Rust `26.49 ms`, **5.73x** vs Go `55.83 ms`, **5.82x** vs Node `56.69 ms`, **366.26x** vs Python/NumPy `3,569.00 ms`).
- **`pbf_xy_1024_30x4` (`#1` overall):** Alien **27.54 ms** (**2.83x** vs C `78.08 ms`, **3.44x** vs Rust `94.75 ms`, **5.41x** vs Go `148.89 ms`, **7.10x** vs Node `195.61 ms`, **433.10x** vs Python/NumPy `11,928.50 ms`).
- **`xpbd_xyz_576_3192_60x4` (`#1` overall):** Alien **17.35 ms** (**2.45x** vs Rust `42.57 ms`, **2.48x** vs C `42.96 ms`, **2.92x** vs Go `50.67 ms`, **7.53x** vs Node `130.54 ms`, **370.19x** vs Python/NumPy `6,421.33 ms`).
