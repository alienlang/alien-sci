# Semidefinite Programming (SDP) 6-Language Benchmark

Head-to-head single-CPU comparison of Alien (`exp.sdp_core`, `exp.sdp_ipm`, `exp.sdp_admm`) against C11, Rust, Go, Node (V8), and Python/NumPy. The Alien, C, Rust, Go, and Node arms implement the same contiguous TRED2+TQL2, Cholesky, HKM IPM, and CSR Ruiz + AA-II HSDE-ADMM kernels (Alien's production library calls also include input validation, scaling normalization, and Cholesky PD line-search safeguards, making the comparison conservative for Alien); Python/NumPy calls single-threaded LAPACK (`eigh`/`eigvalsh`/`cholesky`) inside the same outer algorithms.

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
