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

Recorded across 5 interleaved rotated rounds x 3 inner reps with CPU pinning (`taskset -c 140` for 1c, `taskset -c 140-147` for 8c; Go runs with `GOMAXPROCS=1` for 1c and `GOMAXPROCS=8` for 8c; `clang 23.1.3`, `rustc 1.100.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.9.25 / NumPy 2.0.2`; C sanitizers were skipped in this snapshot because no sanitizer runtime was linked).

- **`dm_noisy6` (6q noisy DM, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **3.46 ms** (`#1`)
  - **C (`-O3 native`):** 3.69 ms (`1.07x` slower than Alien)
  - **Rust (`-O3 native`):** 5.81 ms (`1.68x` slower)
  - **Go (`v3`):** 6.38 ms (`1.84x` slower)
  - **Node (V8):** 9.77 ms (`2.82x` slower)
  - **Python/NumPy:** 60.39 ms (`17.45x` slower)
- **`sv_qft18` (18q SV, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **21.06 ms** (`#1`)
  - **C (`-O3 native`):** 25.11 ms (`1.19x` slower than Alien)
  - **Rust (`-O3 native`):** 29.04 ms (`1.38x` slower)
  - **Go (`v3`):** 34.11 ms (`1.62x` slower)
  - **Node (V8):** 43.75 ms (`2.08x` slower)
  - **Python/NumPy:** 136.16 ms (`6.47x` slower)
- **`sv_qft18_8c` (18q SV, 8c, `#1` across all 4 compiled parallel arms):**
  - **Alien (`-O2`):** **10.98 ms** (`#1`)
  - **Go (`v3`):** 20.54 ms (`1.87x` slower than Alien)
  - **C (`-O3 native`):** 20.99 ms (`1.91x` slower)
  - **Rust (`-O3 native`):** 23.45 ms (`2.13x` slower)
- **`stab_512` (512q CHP, 1c, beats Rust/Go/Node/Python; `+0.4%` near-tie vs Clang 23):**
  - **Alien (`-O2`):** **4.03 ms** (beats Rust `4.22 ms` [`1.05x`], Go `5.94 ms` [`1.47x`], Node `11.30 ms` [`2.80x`], Python `124.31 ms` [`30.83x`]; within `0.4%` of Clang 23.1.3 `4.02 ms`, down from `5.51 ms`)

### Optimization Summary

- **`dm_noisy6` (`#1`, `3.46 ms`):** Unified `2*d2` real/imaginary buffer (`lib/quantum_dm.aln`) enabled zero-copy single-pass in-place `Rz`, 8-lane two-latch `Ry` and off-diagonal noise scaling, zero-spill 5-GPR noise kernels, and flat single-call L1d-resident CNOT column swaps, beating C `-O3 -march=native` (`1.07x`) with bit-exact checksum parity (`1000000:18829:110408:9882`).
- **`sv_qft18` & `sv_qft18_8c` (`#1`, `21.06 ms` 1c / `10.98 ms` 8c):** L1d-blocked AVX2 QFT butterfly kernels and `swap-hi3` parallel QFT dispatch (`lib/quantum_sv_kern.aln`, `lib/quantum_sv.aln`) lead every compiled arm on both 1 core (**1.19x** C / **1.38x** Rust) and 8 cores (**1.87x** Go / **1.91x** C / **2.13x** Rust) with exact checksum parity (`1000000:-2492012:1149861:79729`).
- **`stab_512` (`4.03 ms`, `4/4` sweep over Rust/Go/Node/Python):** 64-bit AVX2 column-major tableau updates (`lib/quantum_stab.aln`) cut runtime from `5.51 ms` to `4.03 ms`, beating Rust (`4.22 ms`) and Go (`5.94 ms`) and closing within `0.4%` of Clang 23.1.3 (`4.02 ms`).

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
