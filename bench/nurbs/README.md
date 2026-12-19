# NURBS CAD benchmark

From the repository root, put `build/` on `PATH` and run:

```sh
./bench/nurbs/run.aln /tmp 0 3
```

Pass an existing scratch parent, an allowed Linux CPU index, and optionally the number of interleaved rounds (default 3). The runner records `uptime`, prints each raw sample, and reports median milliseconds. Builds, interpreter startup, fixture construction, V8's five full warmups, sanitizer execution, and output formatting are outside the timed intervals. Tool overrides are `NURBS_CC`, `NURBS_SAN_CC`, `NURBS_RUSTC`, `NURBS_GO`, `NURBS_NODE`, and `NURBS_PYTHON`. The Python arm needs NumPy for fixture generation, but uses the same scalar timed kernels rather than delegating to BLAS. Set `NURBS_SAN_CC` to a compiler with ASan, UBSan and LSan runtimes installed if the regular C compiler cannot link them.

- **Bicubic grid:**
  - **Timed operations:** 16,384 rational positions, normals and Gaussian/mean curvature values on a 128 by 128 grid
  - **Quantized checksum:** 1555374101
- **Global cubic curve:**
  - **Timed operations:** Chord parameters, averaged knots, a seven-diagonal solve for 4,096 3D data points, and 16,384 rational curve evaluations
  - **Quantized checksum:** 1272821939
- **Projection:**
  - **Timed operations:** 1,000 queries on the same rational bicubic patch: a 5 by 5 grid followed by projected Newton with LM fallback and backtracking from distinct interior, edge and tied-minimum seeds
  - **Quantized checksum:** 1891996434

All six arms use the same fixtures, scalar basis/derivative recurrence, separable homogeneous tensor evaluation, quotient rule, elimination order and projection algorithm. The Alien arm calls the checked public APIs; standalone references use the fixed benchmark dimensions. C, Rust and Go put the hot per-sample workspace in fixed-size stack arrays, and V8 reuses its tensor scratch across serial calls. The checksums accumulate `floor(x*100000+0.5)` in lane order with a rolling 32-bit hash. The runner rejects a missing arm, a timing or checksum mismatch, or a sanitizer finding. C uses `-O3 -march=native -ffp-contract=off`; Rust uses `-C opt-level=3 -C target-cpu=native`. All workloads run on one pinned CPU, including the warmed V8 sample.

## Reference Results (7 Interleaved Rounds, Pinned Core)

Fresh runner-generated medians live in [`results.json`](results.json) (pass `--out-json <path>` or set `ALIEN_OUT_JSON`; CPU 66, 7 rounds, all 18 arms `med/min <= 1.041` [max Alien `1.034`], GCC 15.2.1, rustc 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean). Alien sweeps **3/3 (`100%`) `#1`** (`2.41x` equal-suite geomean vs best native):

- **Bicubic grid (128x128, `#1` overall):** Alien `-O2` **5.49 ms** (**1.69x** vs C `9.26 ms`, **1.78x** vs Rust `9.77 ms`, **3.65x** vs Go `20.03 ms`, **4.38x** vs Node `24.02 ms`, **246.58x** vs Python `1,353.47 ms`).
- **Global cubic curve (4,096 pts + 16,384 evals, `#1` overall):** Alien `-O2` **0.75 ms** (**2.18x** vs Rust `1.64 ms`, **2.21x** vs C `1.67 ms`, **3.48x** vs Go `2.62 ms`, **7.22x** vs Node `5.43 ms`, **258.04x** vs Python `194.14 ms`).
- **Projections (1,000 queries, `#1` overall):** Alien `-O2` **4.51 ms** (**3.81x** vs C `17.17 ms`, **4.22x** vs Rust `19.06 ms`, **8.56x** vs Go `38.64 ms`, **10.61x** vs Node `47.89 ms`, **580.35x** vs Python `2,619.42 ms`).
