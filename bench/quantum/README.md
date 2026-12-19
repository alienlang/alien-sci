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

Recorded across 7 interleaved rotated rounds x 3 inner reps with CPU pinning (`taskset -c 12` for 1c, `taskset -c 8-15` for 8c; Go runs with `GOMAXPROCS=1` for 1c and `GOMAXPROCS=8` for 8c; GCC 15.2.1, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.12.15 / NumPy 2.5.5`; Clang 21.1.0 C ASan+UBSan+LSan clean across every workload; `1.64x` equal-suite geomean vs best native):

- **`dm_noisy6` (6q noisy DM, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **1.38 ms** (`#1`)
  - **C (`-O3 native`):** 3.72 ms (`2.69x` slower than Alien)
  - **Rust (`-O3 native`):** 6.00 ms (`4.34x` slower)
  - **Go (`v3`):** 6.37 ms (`4.61x` slower)
  - **Node (V8):** 9.94 ms (`7.19x` slower)
  - **Python/NumPy:** 57.79 ms (`41.79x` slower)
- **`sv_qft18` (18q SV, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **11.90 ms** (`#1`)
  - **C (`-O3 native`):** 21.46 ms (`1.80x` slower than Alien)
  - **Rust (`-O3 native`):** 29.07 ms (`2.44x` slower)
  - **Go (`v3`):** 34.35 ms (`2.89x` slower)
  - **Node (V8):** 44.21 ms (`3.72x` slower)
  - **Python/NumPy:** 132.15 ms (`11.11x` slower)
- **`sv_qft18_8c` (18q SV, 8c, `#1` across all 4 compiled parallel arms):**
  - **Alien (`-O2`):** **8.76 ms** (`#1`)
  - **Go (`v3`):** 12.77 ms (`1.46x` slower than Alien)
  - **C (`-O3 native`):** 14.49 ms (`1.65x` slower)
  - **Rust (`-O3 native`):** 16.89 ms (`1.93x` slower)
- **`stab_512` (512q CHP, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **3.73 ms** (`#1`: beats C `3.79 ms` [`1.01x`], Rust `4.21 ms` [`1.13x`], Go `5.92 ms` [`1.59x`], Node `11.25 ms` [`3.01x`], Python `112.43 ms` [`30.12x`])

### Optimization Summary

- **4/4 `#1` clean sweep across all 6 languages:**
  - **`dm_noisy6` (`#1`, `1.38 ms`):** Unified `2*d2` real/imaginary buffer (`lib/quantum_dm.aln`) enabled zero-copy single-pass in-place `Rz`, 8-lane two-latch `Ry` and off-diagonal noise scaling, zero-spill 5-GPR noise kernels, and flat single-call L1d-resident CNOT column swaps, beating C `-O3 -march=native` (**2.69x**) with bit-exact checksum parity (`1000000:18829:110408:9882`).
  - **`sv_qft18` & `sv_qft18_8c` (`#1`, `11.90 ms` 1c / `8.76 ms` 8c):** L1d-blocked AVX2 QFT butterfly kernels and `swap-hi3` parallel QFT dispatch (`lib/quantum_sv_kern.aln`, `lib/quantum_sv.aln`) lead every compiled arm on both 1 core (**1.80x** C / **2.44x** Rust) and 8 cores (**1.46x** Go / **1.65x** C / **1.93x** Rust) with exact checksum parity (`1000000:-2492012:1149861:79729`).
  - **`stab_512` (`#1`, `3.73 ms`):** 64-bit AVX2 column-major tableau updates (`lib/quantum_stab.aln`) beat C `-O3 -march=native` (**1.01x**), Rust (**1.13x**), and Go (**1.59x**).

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
