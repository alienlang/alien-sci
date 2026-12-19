# Semidefinite Programming (SDP) 6-Language Benchmark

Head-to-head single-CPU comparison of Alien (`sdp_core`, `sdp_ipm`, `sdp_admm`) against C11, Rust, Go, Node (V8), and Python/NumPy. The Alien, C, Rust, Go, and Node arms implement the same contiguous TRED2+TQL2, Cholesky, HKM IPM, and CSR Ruiz + AA-II HSDE-ADMM kernels (Alien's production library calls also include input validation, scaling normalization, and Cholesky PD line-search safeguards, making the comparison conservative for Alien); Python/NumPy calls single-threaded LAPACK (`eigh`/`eigvalsh`/`cholesky`) inside the same outer algorithms.

## Workloads

- **`admm_maxcut48`**: SCS-style Homogeneous Self-Dual Embedding ADMM solving a 48-node weighted Max-Cut SDP (`48x48` PSD cone, `m = 48`, `p = 1176`) with 5-sweep cone-preserving Ruiz equilibration, cached CSR Cholesky KKT, over-relaxation (`alpha = 1.5`), and safeguarded Type-II Anderson acceleration (`mem = 8`) to `1e-6` relative KKT/gap accuracy.
- **`ipm_dense20`**: Primal-dual HKM (HRVW/KSH/M) Mehrotra predictor-corrector interior-point solver on a dense strictly feasible SDP (`n = 20`, `m = 24`) with Cholesky Schur complement and exact congruence eigenvalue line search to `1e-10` relative duality gap.
- **`psd_proj32`**: Batch of 200 dense symmetric `32x32` exact PSD cone projections (`Pi_{S_+^32}`) via Householder tridiagonalization (`TRED2`), Wilkinson-shift implicit QL (`TQL2`), and Moreau spectral reconstruction.

## Compiler Flags & Methodology

- **Alien**: `build/alien -O2 --caps io --strict-types --lib-dir lib`
- **C**: `-std=c11 -O3 -march=native -ffp-contract=fast -Wall -Wextra -Werror` (plus ASan + UBSan + LSan verification)
- **Rust**: `rustc --edition=2021 -D warnings -C opt-level=3 -C target-cpu=native`
- **Go**: `GOAMD64=v3 CGO_ENABLED=0 GOTOOLCHAIN=local go build`
- **Node**: warmed in-process `Float64Array` execution (`UV_THREADPOOL_SIZE=1`)
- **Python/NumPy**: single-threaded BLAS (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1`)

All six arms run interleaved on one pinned logical CPU via `taskset -c <cpu>`, rotating start order across rounds, verifying identical quantized checksums on every sample, and recording `uptime` before and after.

## Reproduction

```bash
chmod +x bench/sdp/run.aln
./bench/sdp/run.aln 5 4 3 2
```

Recorded measurements are stored in [`results.json`](results.json).

## Latest Verified Results (`results.json`, CPU 40, 7 Rounds x 3 Reps, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All compiled & Python arms `med/min <= 1.012` (Node `ipm_dense20` `1.533` JIT jitter disclosed), exact 6-language checksum parity (`121387357`, `768820544`, `953568940`), `1.46x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`admm_maxcut48` (`#1` overall):** Alien **11.22 ms** (**1.69x** vs C `18.94 ms`, **1.98x** Rust `22.16 ms`, **3.27x** Go `36.65 ms`, **5.20x** Node `58.29 ms`, **5.25x** Python/NumPy `58.93 ms`).
- **`ipm_dense20` (`#1` overall):** Alien **4.68 ms** (**1.49x** vs C `6.97 ms`, **1.64x** Rust `7.69 ms`, **1.87x** Python/NumPy `8.76 ms`, **2.22x** Go `10.40 ms`, **8.00x** Node `37.47 ms`).
- **`psd_proj32` (`#1` overall):** Alien **9.96 ms** (**1.24x** vs C `12.33 ms`, **1.32x** Rust `13.16 ms`, **2.37x** Go `23.60 ms`, **2.41x** Python/NumPy `24.00 ms`, **3.51x** Node `34.98 ms`).
