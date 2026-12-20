# Exact-sign 3D geometry benchmark

The six arms use the same dyadic LCG inputs and incremental algorithms. No arm calls Qhull, CGAL, TetGen or SciPy during timing. The workloads are:

1. Build a conflict-set convex hull of 20,000 points from an ellipsoid and a box.
2. Build a Bowyer-Watson tetrahedralization and its neighbor table for 2,000 sites. All arms use the same shuffle, ideal exterior vertex, and lift-cofactor rule.
3. Walk 20,000 interior queries starting each walk at the previous hit; return the containing cell and four barycentric weights.

Fixture construction, process startup, compilation and output hashing are outside the timed regions. The hull and mesh hashes cover ordered connectivity, including the tet neighbors. The query checksum covers ordered hit IDs and each weight quantized to one-millionth. The runner rejects any sample with a wrong count or checksum. The C arm must also match under AddressSanitizer, UndefinedBehaviorSanitizer and LeakSanitizer.

The reference ports use the fixture's explicit range bound: each site difference has magnitude at most 511, and every degree-five integer partial sum is below `2^53`. The queries have a denominator of at most 32, so degree-three signed volumes are also exact in binary64. The Alien arm calls the public general-purpose APIs, including validation and the adaptive predicate and rational barycentric paths. The same geometric operations and answers are compared, not identical representations or validation overhead. Python uses NumPy for batches of the same cavity scan; Node warms each of the three kernels before sampling. C sorts the removed half-faces to cancel twins; other arms use a map and sort the remaining boundary. These are implementation differences, not alternative hull or tetrahedralization algorithms.

## Reproduce

From the repository root with the native toolchain built and `build/` on `PATH`:

```sh
PATH="$PWD/build:$PATH" ./bench/hull3d/run.aln 0 3
```

Replace `0` with an available logical CPU. The runner pins each arm to that CPU, rotates the starting language each round, and writes [raw samples, medians, checksums and uptime](results.json). An optional third argument sets the output path. Compiler options include `gcc -O3 -march=native -ffp-contract=fast`, `rustc -C opt-level=3 -C target-cpu=native`, `GOAMD64=v3`, and Alien `-O2 --strict-types`. Runtime threads are limited to one. Override tool discovery with `HULL3D_CC`, `HULL3D_SAN_CC`, `HULL3D_RUSTC`, `HULL3D_GO`, `HULL3D_NODE` or `HULL3D_PYTHON`.

To regenerate the independent Fraction signs and SciPy hull references used by the test suite, run `python3 bench/hull3d/oracle.py` with NumPy and SciPy installed. The regular pure test suite uses pinned references and does not require either Python package.

## Latest Verified Results (`results.json`, CPU 60, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All compiled and NumPy arms `med/min <= 1.045` (max Alien `1.045`; Node `walk` `1.173` disclosed), exact 6-language ordered checksum parity (`212:1528921105`, `12998:2153573922`, `3895149696`), `2.94x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`hull` (`#1` overall):** Alien **5.61 ms** (**2.00x** vs Rust `11.23 ms`, **2.16x** C `12.15 ms`, **19.84x** Go `111.36 ms`, **20.07x** Node `112.67 ms`, **305.69x** Python/NumPy `1,716.04 ms`).
- **`tet` (`#1` overall):** Alien **18.70 ms** (**8.69x** vs Rust `162.45 ms`, **9.37x** C `175.12 ms`, **55.49x** Node `1,037.63 ms`, **96.96x** Go `1,813.08 ms`, **160.26x** Python/NumPy `2,996.63 ms`).
- **`walk` (`#1` overall):** Alien **9.18 ms** (**1.46x** vs Rust `13.39 ms`, **1.49x** C `13.70 ms`, **7.82x** Go `71.83 ms`, **9.26x** Node `85.01 ms`, **136.05x** Python/NumPy `1,248.96 ms`).
