# Multivariate probability benchmark

From the repository root, with `build` on `PATH`:

```sh
./bench/dist_copula/run.aln /tmp 0 3
```

Replace `0` with a quiet logical CPU in the current affinity mask. The runner requires Clang or GCC, Rust, Go, Node, Python with NumPy, `taskset`, `timeout`, and a C compiler with ASan, UBSan, and LSan. Override tools with `CC`, `DIST_SAN_CC`, `RUSTC`, `GO`, `NODE`, or `ALIEN_PYTHON_BIN`. The C timing arm uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3`. Node warms each kernel before timing. NumPy loads the contiguous fixture; the timed Python code uses scalar loops to match the other arms.

The same little-endian binary64 slab and same scalar algorithm feed every language. [`alien_arm.aln`](alien_arm.aln) is the benchmark kernel source; [`portable.py`](portable.py) emits the C, Rust, Go, JavaScript, and Python kernels directly from its typed arithmetic and loops. None of the comparison arms runs another language or calls a shared native numerical library beyond ordinary scalar math operations. Setup, fixture decoding and Node warm-up are not timed.

- **8D Gaussian boxes:** 200 boxes, four 2,048-row digitally shifted Sobol replicates per box. Fixed equicorrelation Cholesky factor and tabulated standard-normal transforms are shared fixture inputs.
- **Gaussian, Clayton and Gumbel MLE:** 100,000 paired observations. Each fit runs the same 36 golden-section updates with the same ordered likelihood sweep. Margin transformations are prepared once in the fixture.
- **GEV and GPD MLE:** 100,000 observations per law. Both fits use the same finite-difference damped Newton probes and support checks. GPD location is fixed at the threshold.

This measures matched numerical algorithms, not cold imports, API validation, or the public solvers' additional convergence and diagnostics paths. The package tests separately cover those paths, adaptive covariance ordering, special-function accuracy, and cross-target determinism.

The runner checks that the Go arm uses the same branch-based min, max, and clamp as Alien. It rotates the order each round, records uptime, verifies three exact quantized checksums for every arm against the sanitized C run, then writes [`results.json`](results.json). A failed or unavailable sanitizer or a checksum mismatch prevents publication.

## Latest Verified Results (CPU 104, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean, `med/min <= 1.019`)

- **Gaussian, Clayton and Gumbel MLE (`copula_mle`):** Alien **469.18 ms** (`#1` overall; beats Rust `530.01 ms` [**1.13x**], C `549.48 ms` [**1.17x**], Node `847.05 ms` [**1.81x**], Go `971.52 ms` [**2.07x**], Python `6,452.84 ms` [**13.75x**]) via zero-`divsd`, frameless, 256-entry centered `quant_math/qk-log1p` (`<= 0.57 ULP` across IEEE-754 inputs).
- **8D Gaussian boxes (`mvn`, Active WIP vs Go):** Alien **547.24 ms** (beats C `580.25 ms` [**1.06x**], Rust `586.94 ms` [**1.07x**], Node `637.40 ms` [**1.16x**], Python `17,166.88 ms` [**31.37x**]; within `1.049x` of Go `521.46 ms`) via fused `b_points` recurrence.
- **GEV and GPD MLE (`evt_mle`, Active WIP vs Rust/C):** Alien **397.44 ms** (beats Go `509.13 ms` [**1.28x**], Node `724.49 ms` [**1.82x**], Python `4,987.65 ms` [**12.55x**]; vs Rust `314.94 ms`, C `320.89 ms`).

## Open Compiler Optimization Opportunities (Active WIP)

- **Branchless float select and hardware FMA3 (`mvn`, `evt_mle`):** `(if (f64> p 0.5) (f64- 0.0 pz) pz)` in `b_points` lowers to a 50%-mispredicted conditional jump instead of branchless sign-flip / `cmov`, and `b_evt_loss` spills loop-carried `f64` parameters across calls to `ml.math_pure/exp-k`. Callee-saved XMM allocation across pure math calls and direct hardware FMA3 lowering are Active WIP.
