# 3D geometry benchmark

After building the native tools, put `build/` on `PATH` and run from the repository root:

```sh
./bench/geom3d/run.aln "${TMPDIR:-/tmp}" 31 5
```

Choose an idle logical CPU in the process affinity mask. The runner uses the same CPU for every arm, rotates the first arm each round, records `uptime` before and after each round, and reports median microseconds. Each program measures wall-clock time inside the process, excluding tool startup, fixture generation, and final validation of the emitted benchmark checksum. Setup and allocations inside each kernel are included. All binaries are built in a fresh directory below the scratch parent.

- **Incremental 3D hull:**
  - **Input:** 20,000 uniform dyadic points, 32-bit LCG seed `1703019`
  - **Pinned output `V:F:rounded_volume`:** `135:266:7947787`, volume × 1,000,000
- **Indexed Marching Cubes:**
  - **Input:** 64³ cells (65³ samples), signed distance to a 2 × 0.9 × 2 box minus a radius-0.65 sphere
  - **Pinned output `V:F:rounded_volume`:** `10082:20164:2586`, volume × 1,000
- **Garland-Heckbert QEM:**
  - **Input:** Unit icosphere, 5,120 to 512 faces
  - **Pinned output `V:F:rounded_volume`:** `258:512:41`, volume × 10

Quantization is `floor(volume × scale + 0.5)`. The QEM bin is deliberately coarser: different tie orders on a symmetric sphere can produce different, equally valid contraction sequences. The counts and bins must match exactly; the check does not claim identical connectivity. The independent test suite measures actual volume error more tightly and verifies winding, topology and cross-target determinism.

The native references are standalone implementations for these fixtures, with no calls into Alien or a shared C library. The Python arm uses NumPy for bulk sampling, geometry and quadric linear algebra. The Alien arm calls the general-purpose checked public APIs: incremental 3D hull uses exact arithmetic predicates, Marching Cubes uses precomputed unambiguous cube tables with relative-scale safety checks and work-limit enforcement (falling back to full topology validation on exact-zero, boundary-zero, ambiguous, or extreme-scale cases), and QEM enforces exact 64-bit cost ordering with link-condition and triangle-orientation checks on every accepted collapse. The reference arms specialize to the input distributions and dimensions, use sorted QEM candidate queues, and do not repeat the full general-purpose topology or domain validation. The measurements compare implementations, not CGAL, libigl, or another packaged engine.

Prerequisites: Linux `taskset`, `timeout`, `uptime`, `mktemp`, GCC, Rust, Go, Node and Python with NumPy. Optional executable overrides: `GEOM3D_CC`, `GEOM3D_SAN_CC`, `GEOM3D_RUSTC`, `GEOM3D_GO`, `GEOM3D_NODE`, and `GEOM3D_PYTHON`. C uses `-O3 -march=native -ffp-contract=off`, Rust uses `opt-level=3` and `target-cpu=native`, Go uses `CGO_ENABLED=0`, and Alien uses `-O2`. The sanitizer arm separately compiles and checks all three C workloads with ASan, UBSan, and LSan. Missing sanitizer libraries are reported as a skip, not a pass.

The [recorded comparison](results.json) includes the raw nanoseconds, medians and round-boundary load averages from seven interleaved rounds. Run `./tests/run_pkg_test.aln geom3d` for the pure correctness and malformed-input gates.

## Latest Verified Results (`results.json`, CPU 154, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.118` (max Alien `1.020`), exact 6-language checksum parity (`135:266:7947787`, `10082:20164:2586`, `258:512:41`), `2.22x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **Incremental 3D hull (`hull`, `#1` overall):** Alien **5.74 ms** (**3.67x** vs C `21.08 ms`, **4.54x** Rust `26.10 ms`, **7.06x** Go `40.53 ms`, **29.84x** Node `171.38 ms`, **52.09x** Python/NumPy `299.21 ms`).
- **Indexed Marching Cubes (`marching_cubes`, `#1` overall):** Alien **3.43 ms** (**1.97x** vs Rust `6.78 ms`, **3.02x** C `10.36 ms`, **4.87x** Go `16.71 ms`, **22.37x** Node `76.81 ms`, **63.48x** Python/NumPy `217.93 ms`).
- **Garland-Heckbert QEM (`qem`, `#1` overall):** Alien **8.57 ms** (**1.50x** vs Rust `12.86 ms`, **1.91x** C `16.36 ms`, **5.97x** Go `51.20 ms`, **53.94x** Python/NumPy `462.37 ms`, **58.66x** Node `502.75 ms`).
