# Multiple-view geometry benchmark

From the repository root with `build/` on `PATH`:

```sh
./bench/mvg/run.aln "${TMPDIR:-/tmp}" 2 5
```

Use an idle CPU allowed by `taskset`, including an idle SMT sibling. The runner
rotates the language order, pins each process to that CPU, and records uptime
around every round in [`results.json`](results.json). It excludes fixture I/O,
compilation, Node warmup and checksumming from the timed windows. `MVG_PYTHON`,
`MVG_CC`, `MVG_SAN_CC`, `MVG_RUSTC`, `MVG_GO`, and `MVG_NODE` accept absolute
paths to alternate tools. Python needs NumPy; the production Alien modules have
no external numerical dependencies.

- **Schur BA:** 12 cameras, 200 landmarks, 1,600 observations, at most 20 LM
  trials. Camera zero and landmark zero's Z coordinate are fixed. The workloads
  use the same sparse observation adjacency, analytic Jacobians, damped point
  inverses, reduced Cholesky system, and adaptive acceptance rules.
- **LO-RANSAC H:** 400 matches, 35% deliberate outliers, and 500 distinct-point
  samples with a shared 32-bit LCG. Each arm fits normalized DLT, scores
  symmetric transfer error, and refits each improved consensus up to four times.
- **EPnP + LM:** 500 different spatial frames, each with 40 exact distorted
  measurements. Each arm computes PCA controls, undistorts the pixels, solves
  the EPnP nullspace and metric scale, tests both signs by cheirality and
  reprojection, and refines on SE(3). The exact spatial fixture exercises the
  one-dimensional EPnP branch; the Alien test suite covers planar pose and
  outlier recovery separately.

C11, Rust, Go and Node are generated from the same scalar reference used by the
Python arm. NumPy constructs the fixture, decodes its binary64 values and
quantizes checksums; timed Python kernels use the same scalar algorithm rather
than substituting a black-box optimizer. Alien calls the public library APIs.
SVD in both implementations uses QR pre-reduction for tall problems and
one-sided Jacobi; implementation-specific floating-point rounding and execution
costs are not forced to match. Node warms up on 1,500 homography samples and
1,000 EPnP frames, as well as three complete BA runs. C uses `-O3 -march=native
-ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses
`GOAMD64=v3`. Clang C11 `-Wall -Wextra -Werror` independently runs the complete
fixture under ASan, UBSan and LSan.

Results are only written when all six arms and the sanitized reference agree
with checksums computed from the planted geometry. Hashes cover all optimized
poses and landmarks, every normalized homography lane and mask entry, and all
500 camera transforms, quantized to `1e-6` with FNV-1a over 32-bit lane values.

## Open Compiler Optimization Opportunities

- **Schur BA (`15.67 ms` Alien vs `9.60 ms` Rust / `11.95 ms` C, Active WIP):** LO-RANSAC H (`6.32 ms`) ranks `#1` (`5.5x` faster than C/Rust). On Schur BA, fixed-size `6x6`, `3x3`, and `2x3` unrolled outer products and dense updates auto-vectorize into AVX2+FMA3 in C/Rust, while Alien AIR currently emits scalar `mulsd`/`addsd` on constant-offset unrolled blocks and retains bounds checks on non-unit-stride scatter updates.
- **EPnP + LM (`28.74 ms` Alien vs `24.20 ms` C / `27.62 ms` Rust, Active WIP):** Closing the `1.19x` gap to C requires SLP/AVX2 vectorization of fixed-size `12x12` QR/Jacobi and `6x6` normal-equation kernels plus scalarized temporary accumulation without redundant slice bounds checks.
