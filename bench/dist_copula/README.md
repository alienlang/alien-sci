# Multivariate probability benchmark

From the repository root, with `build` on `PATH`:

```sh
./bench/dist_copula/run.aln /tmp 0 3
```

Replace `0` with a quiet logical CPU in the current affinity mask. The runner requires Clang or GCC, Rust, Go, Node, Python with NumPy, `taskset`, `timeout`, and a C compiler with ASan, UBSan, and LSan. Override tools with `CC`, `DIST_SAN_CC`, `RUSTC`, `GO`, `NODE`, or `ALIEN_PYTHON_BIN`. The C timing arm uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`. Node warms each kernel before timing. NumPy loads the contiguous fixture; the timed Python code uses scalar loops to match the other arms.

The same little-endian binary64 slab and same scalar algorithm feed every language. [`alien_arm.aln`](alien_arm.aln) is the benchmark kernel source; [`portable.py`](portable.py) emits the C, Rust, Go, JavaScript, and Python kernels directly from its typed arithmetic and loops. None of the comparison arms runs another language or calls a shared native numerical library beyond ordinary scalar math operations. Setup, fixture decoding and Node warm-up are not timed.

| Workload | Timed work |
|---|---|
| 8D Gaussian boxes | 200 boxes, four 2,048-row digitally shifted Sobol replicates per box. Fixed equicorrelation Cholesky factor and tabulated standard-normal transforms are shared fixture inputs. |
| Gaussian, Clayton and Gumbel MLE | 100,000 paired observations. Each fit runs the same 36 golden-section updates with the same ordered likelihood sweep. Margin transformations are prepared once in the fixture. |
| GEV and GPD MLE | 100,000 observations per law. Both fits use the same finite-difference damped Newton probes and support checks. GPD location is fixed at the threshold. |

This measures matched numerical algorithms, not cold imports, API validation, or the public solvers' additional convergence and diagnostics paths. The package tests separately cover those paths, adaptive covariance ordering, special-function accuracy, and cross-target determinism.

The runner checks that the Go arm uses the same branch-based min, max, and clamp as Alien. It rotates the order each round, records uptime, verifies three exact quantized checksums for every arm against the sanitized C run, then writes [`results.json`](results.json). A failed or unavailable sanitizer or a checksum mismatch prevents publication.
