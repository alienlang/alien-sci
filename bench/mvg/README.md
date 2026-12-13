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
The foreign baselines compute the EPnP nullspace via QR pre-reduction and
one-sided Jacobi right-SVD on the 80x12 matrix, whereas `lib/mvg_pnp.aln`
forms the 12x12 Gram matrix and extracts the null vector via Cholesky inverse
iteration (skipping the full 80x12 SVD); implementation-specific floating-point
rounding and execution costs are not forced to match. Node warms up on 1,500 homography samples and
1,000 EPnP frames, as well as three complete BA runs. C uses `-O3 -march=native
-ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses
`GOAMD64=v3`. Clang C11 `-Wall -Wextra -Werror` independently runs the complete
fixture under ASan, UBSan and LSan.

Results are only written when all six arms and the sanitized reference agree
with checksums computed from the planted geometry. Hashes cover all optimized
poses and landmarks, every normalized homography lane and mask entry, and all
500 camera transforms, quantized to `1e-6` with FNV-1a over 32-bit lane values.

## Verified Results & Parity Disclosure (`results.json`, CPU 151, 3 Rounds, GCC 15.2.1, Clang 21.1.0 ASan+UBSan+LSan Clean)

- **Schur BA (matched `#1`):** Alien **8.79 ms (`#1`)** vs Rust `9.88 ms` (`1.12x`), C `11.84 ms` (`1.35x`), Go `28.87 ms`, Node `41.55 ms`, Python `2530.43 ms`.
- **LO-RANSAC H (matched `#1`):** Alien **6.35 ms (`#1`)** vs C `34.54 ms` (`5.44x`), Rust `34.85 ms` (`5.48x`), Go `35.23 ms`, Node `51.55 ms`, Python `2251.79 ms`.
- **EPnP + LM (algorithmic difference disclosed; matched SVD parity is Active WIP):** Alien `17.22 ms` (`12x12` Gram + Cholesky inverse iteration in `lib/mvg_pnp.aln`) vs `80x12` SVD baselines C `24.19 ms` (`1.41x`), Rust `28.04 ms` (`1.63x`), Go `33.82 ms`, Node `74.06 ms`, Python `2615.39 ms`.
