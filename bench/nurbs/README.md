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
