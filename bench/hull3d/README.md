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
