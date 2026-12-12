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
