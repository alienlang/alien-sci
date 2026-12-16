# Quantum Circuit Simulator 6-Language Benchmark (`bench/quantum/`)

Apples-to-apples benchmark comparing Alien's pure zero-dependency quantum simulation suite (`lib/quantum_sv.aln`, `lib/quantum_dm.aln`, `lib/quantum_stab.aln`, compiled with `-O2 --strict-types --caps none`) against C (`clang`/`gcc -O3 -march=native -ffp-contract=fast`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go (`GOAMD64=v3`), warmed Node.js (V8), and Python/NumPy.

## Workloads

1. **`sv_qft18` (1 core) and `sv_qft18_8c` (8 cores)**: 18-qubit universal statevector simulation (`262,144` complex amplitudes, split `(re, im)` `f64` arrays). Runs 18 `Ry` + 17 `CNOT` + `Rz(0)` + 18-qubit QFT (18 `H`, 153 `CP`, 9 `SWAP`) + 18 `Rz` + 18 ring `CNOT` (252 gates total). Parallel 8-core arms use Alien `pmap-vec`, C `pthreads`, Rust `std::thread`, and Go goroutines (`GOMAXPROCS=8`), all verifying exact quantized checksum parity (`1000000:-2492012:1149861:79729`).
2. **`stab_512` (1 core)**: 512-qubit Aaronson-Gottesman CHP bit-packed Clifford tableau simulation (5,000 deterministic PRNG `H`/`S`/`CNOT` gates followed by 512 projective Z-basis measurements). Alien, C, Rust, Go, and Node use the same word-outer pre-classified active-column loop, and Python/NumPy uses 2D vectorized bit-array operations (`np.unpackbits`/`np.packbits` + slice XORs). All 6 arms share identical LCG/xorshift PRNG sequences and verify exact measurement outcome checksum parity (`266:1142921199`).
3. **`dm_noisy6` (1 core)**: 6-qubit open-quantum-system density matrix simulation (`64 x 64` Hermitian complex matrix $\rho$, 30 layers of `Ry`, `Rz`, ring `CNOT`, depolarizing noise `p = 0.015`, and amplitude damping `gamma = 0.010`, 900 operations total). All 6 arms verify exact trace, purity, and weighted real/imaginary probe checksum parity (`1000000:18829:110408:9882`).

## Reproducing

```bash
./bench/quantum/run.aln --rounds 5 --reps 3 --out-json bench/quantum/results.json
```

Optional environment overrides: `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC_BIN`, `ALIEN_GO_BIN`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`.

## Results (`bench/quantum/results.json`)

Recorded across 5 interleaved rotated rounds x 3 inner reps with CPU pinning (`taskset -c 140` for 1c, `taskset -c 8-15` for 8c; Go runs with `GOMAXPROCS=1` for 1c and `GOMAXPROCS=8` for 8c; `clang 23.1.3`, `rustc 1.100.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.9.25 / NumPy 2.0.2`; C sanitizers were skipped in this snapshot because no sanitizer runtime was linked).

- **`dm_noisy6` (6q noisy DM, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **3.49 ms** (`#1`)
  - **C (`-O3 native`):** 3.71 ms (`1.06x` slower than Alien)
  - **Rust (`-O3 native`):** 5.79 ms (`1.66x` slower)
  - **Go (`v3`):** 6.38 ms (`1.83x` slower)
  - **Node (V8):** 10.34 ms (`2.96x` slower)
  - **Python/NumPy:** 61.25 ms (`17.56x` slower)
- **`sv_qft18` (18q SV, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **23.32 ms** (`#1`)
  - **C (`-O3 native`):** 25.50 ms (`1.09x` slower than Alien)
  - **Rust (`-O3 native`):** 29.45 ms (`1.26x` slower)
  - **Go (`v3`):** 31.85 ms (`1.37x` slower)
  - **Node (V8):** 45.58 ms (`1.95x` slower)
  - **Python/NumPy:** 155.19 ms (`6.65x` slower)
- **`sv_qft18_8c` (18q SV, 8c, `#1` across all 4 compiled parallel arms):**
  - **Alien (`-O2`):** **15.32 ms** (`#1`)
  - **C (`-O3 native`):** 18.09 ms (`1.18x` slower than Alien)
  - **Go (`v3`):** 18.89 ms (`1.23x` slower)
  - **Rust (`-O3 native`):** 20.79 ms (`1.36x` slower)
- **`stab_512` (512q CHP, 1c, beats Rust/Go/Node/Python; `2.1%` near-tie vs Clang 23):**
  - **Alien (`-O2`):** **4.09 ms** (beats Rust `4.23 ms` [`1.03x`], Go `5.97 ms` [`1.46x`], Node `11.43 ms` [`2.79x`], Python `126.19 ms` [`30.83x`]; within `2.1%` of Clang 23.1.3 `4.01 ms`, down from `5.51 ms`)

### Optimization Summary

- **`dm_noisy6` (`#1`, `3.49 ms`):** Unified `2*d2` real/imaginary buffer (`lib/quantum_dm.aln`) enabled zero-copy single-pass in-place `Rz`, 8-lane two-latch `Ry` and off-diagonal noise scaling, zero-spill 5-GPR noise kernels, and flat single-call L1d-resident CNOT column swaps, beating C `-O3 -march=native` with bit-exact checksum parity (`1000000:18829:110408:9882`).
- **`sv_qft18` & `sv_qft18_8c` (`#1`, `23.32 ms` 1c / `15.32 ms` 8c):** L1d-blocked AVX2 QFT butterfly kernels and `swap-hi3` parallel QFT dispatch (`lib/quantum_sv_kern.aln`, `lib/quantum_sv.aln`) lead every compiled arm on both 1 core (**1.09x** C / **1.26x** Rust) and 8 cores (**1.18x** C / **1.23x** Go / **1.36x** Rust) with exact checksum parity (`1000000:-2492012:1149861:79729`).
- **`stab_512` (`4.09 ms`, `4/4` sweep over Rust/Go/Node/Python):** 64-bit AVX2 column-major tableau updates (`lib/quantum_stab.aln`) cut runtime from `5.51 ms` to `4.09 ms`, beating Rust (`4.23 ms`) and Go (`5.97 ms`) and closing within `2.1%` of Clang 23.1.3 (`4.01 ms`).

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
