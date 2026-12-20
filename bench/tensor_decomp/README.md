# Tensor decomposition benchmark

Run from the repository root after building Alien:

```sh
PATH="$PWD/build:$PATH" ./bench/tensor_decomp/run.aln 5 3 1 2
```

The arguments are interleaved rounds, CPU index, timed repetitions per process, and untimed warmup repetitions per process. The runner puts every process on the same CPU, uses one BLAS/Go thread, records `uptime` before and after, and reports median milliseconds **inside** each process. Compilation, fixture construction, runtime startup, warmups and checksum calculation are not timed. Set `CC`, `RUSTC`, `GO`, `NODE` or `ALIEN_PYTHON_BIN` to override tool discovery; set `SAN_CC` to an executable with sanitizer runtimes (e.g. `clang`) to build and run untimed ASan, UBSan and leak checks for each C workload. A missing optional tool is reported as a skip, not a pass.

- **`tucker`:**
  - **Input:** Dense Park-Miller dyadic `48 x 48 x 48`
  - **Timed pipeline:** ST-HOSVD, 10 HOOI sweeps at rank `(12,12,12)`, reconstruction
- **`cp`:**
  - **Input:** Dense Park-Miller dyadic `40 x 40 x 40`
  - **Timed pipeline:** Rank-12 CP-ALS with 25 sweeps, ridge `1e-8` and deterministic initialization, reconstruction
- **`tt`:**
  - **Input:** Dense `6^6` made from exact rank-three TT cores
  - **Timed pipeline:** TT-SVD at `1e-8`, add a gauge-transformed copy, round at `1e-8`, dot with the input train

Alien `-O2` times the public library. C (`-O3 -march=native -ffp-contract=fast`), Rust (`-C opt-level=3 -C target-cpu=native`), Go (`GOAMD64=v3`), and warmed Node run ports of the same scalar algorithm. Like Alien, every scalar arm gathers contiguous mode blocks, tiles last-axis transposes, and uses row AXPY rather than transpose-and-dot when `k < 16 && n >= 16`. C uses nonaliasing row pointers, Rust uses disjoint row slices over a flat buffer without unsafe code, Go uses contiguous slices, and Node uses typed arrays. The NumPy arm implements the same decomposition algorithms with BLAS products, LAPACK thin Householder QR and pivoted LU, and vectorized Jacobi rotations. All arms use QR-preconditioned one-sided Jacobi SVD, the same axis and update order, and the same stopping and truncation thresholds on these fixtures. Low-level evaluation order, vectorization, validation, and allocation are runtime-specific. The runner rejects any difference in the exact checksummed string: the Frobenius norm and 17 evenly spaced lanes, each quantized to `1e-6`. For TT the lanes are its compressed dot and retained bond ranks. Timings on an overloaded host are not comparable to a quiet pinned run.

The workload order and parameters are shared in [`baseline.py`](baseline.py); [`port.py`](port.py) combines that source with the scalar panel kernels and emits the four standalone comparison programs. Regenerate with `python3 bench/tensor_decomp/port.py` and verify with `python3 bench/tensor_decomp/port.py --check`. Generating the sources is not part of running the benchmark. The test and correctness oracles are separate: `./tests/run_pkg_test.aln tensor_decomp`.

## Latest Verified Results (`results.json`, CPU 74, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All compiled and NumPy arms `med/min <= 1.026` (max Alien `1.025`; Node `tt` `1.406` disclosed), exact 6-language checksum parity, `2.84x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`tucker` (`#1` overall):** Alien **22.57 ms** (**4.22x** vs Rust `95.31 ms`, **6.37x** C `143.81 ms`, **7.56x** Go `170.60 ms`, **14.37x** Node `324.20 ms`, **170.54x** NumPy `3,848.58 ms`).
- **`cp` (`#1` overall):** Alien **9.95 ms** (**2.36x** vs NumPy `23.44 ms`, **3.48x** Rust `34.64 ms`, **5.31x** Go `52.88 ms`, **6.23x** C `62.03 ms`, **11.51x** Node `114.50 ms`).
- **`tt` (`#1` overall):** Alien **1.679 ms** (**1.55x** vs Rust `2.607 ms`, **1.97x** C `3.309 ms`, **2.63x** Go `4.416 ms`, **9.20x** Node `15.45 ms`, **112.29x** NumPy `188.50 ms`).
