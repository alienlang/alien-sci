# Packed 3D point-cloud benchmark

Run from the repository root after building the Alien tools. Choose an idle
logical CPU and an existing scratch directory:

```sh
PATH="$PWD/build:$PATH" ./bench/pcloud/run.aln /tmp 2 3
```

The runner requires a C compiler with a sanitizer runtime, Rust, Go, Node,
Python with NumPy, and Linux `taskset`. `PCLOUD_CC`, `PCLOUD_SAN_CC`,
`PCLOUD_RUSTC`, `PCLOUD_GO`, `PCLOUD_NODE` and `PCLOUD_PYTHON` may name
alternative executables. It writes [results.json](results.json) only after
all arms and the sanitizer run produce the expected checksums.

- **KD-tree:** Builds 50,000 points and runs 10,000 queries at `k=8`.
- **Registration:** Builds a 4,096-point target index, applies 20 Huber
  point-to-plane ICP updates, and evaluates the final weighted RMS.
- **Normals:** Builds a 10,000-point index, finds 16 neighbors per point and
  solves each 3×3 symmetric PCA problem.

All arms read one little-endian binary64 fixture and use contiguous slabs.
The KD-tree and ICP arms implement the same midpoint/median partition, exact
neighbor ordering, and centered/rescaled Huber normal equations. For PCA
normals, the reference arms query the KD-tree directly, while Alien's public
`pcloud-normals` API uses a radius-certified uniform 3D CSR grid with exact
KD-tree fallback for uncertified points (producing identical k-nearest neighbor
sets, centered covariance, cyclic eigensolver results, and bit-exact quantized
checksums). `baseline.py` is the Python arm and the source of the generated C,
Rust, Go and Node kernels. Python uses NumPy-backed buffers, not NumPy or SciPy
solver calls. Alien uses the public library APIs; its per-call allocation
and nominal validation are included. Other arms reuse a few working
buffers within a workload. Node performs two full warmup passes. The
runner rotates the arm order between samples and excludes fixture decoding,
checksum calculation, and startup from the reported times.

Checksums use nearest 2^-20 quantization followed by an FNV-1a update per
lane. The checks cover KD distances and IDs, the final ICP pose and RMS,
and all normal and curvature lanes. The benchmark does not compare calls
against Open3D or SciPy; the independent geometric oracles run with
`./tests/run_pkg_test.aln pcloud`.

## Latest Verified Results (`results.json`, CPU 54, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.029`, exact 6-language FNV-1a checksum parity (`2923437788`, `1847375999`, `2743683812`), `2.51x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **KD-tree (`kd_50000_build_10000x8`, `#1` overall, matched algorithm):** Alien **30.00 ms** (**1.60x** vs C `48.12 ms`, **1.75x** Rust `52.41 ms`, **2.18x** Go `65.51 ms`, **3.39x** Node `101.64 ms`, **64.23x** Python/NumPy `1,926.83 ms`).
- **Huber Point-to-Plane ICP (`plane_icp_4096_huber_20`, `#1` overall, matched algorithm):** Alien **22.33 ms** (**7.89x** vs C `176.27 ms`, **9.34x** Rust `208.53 ms`, **14.40x** Go `321.52 ms`, **27.93x** Node `623.60 ms`, **682.16x** Python/NumPy `15,230.39 ms`).
- **PCA Normals (`pca_normals_10000x16`, `#1` overall, radius-certified 3D grid disclosed above):** Alien **15.04 ms** (**1.25x** vs C `18.79 ms`, **1.39x** Rust `20.96 ms`, **2.41x** Go `36.23 ms`, **3.24x** Node `48.79 ms`, **141.27x** Python/NumPy `2,124.24 ms`).
