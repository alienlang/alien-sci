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

Recorded across 5 interleaved rotated rounds x 3 inner reps with CPU pinning (`taskset -c 140` for 1c, `taskset -c 8-15` for 8c; Go runs with `GOMAXPROCS=1` for 1c and `GOMAXPROCS=8` for 8c; `clang 23.1.3`, `rustc 1.99.1`, `go 1.27.3`, `Node v24.19.0`, `Python 3.9.25 / NumPy 2.0.2`; C sanitizers were skipped in this snapshot because no sanitizer runtime was linked).

- **`dm_noisy6` (6q noisy DM, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **3.45 ms** (`#1`)
  - **C (`-O3 native`):** 3.68 ms (`1.06x` slower than Alien)
  - **Rust (`-O3 native`):** 5.93 ms (`1.72x` slower)
  - **Go (`v3`):** 6.44 ms (`1.86x` slower)
  - **Node (V8):** 9.85 ms (`2.85x` slower)
  - **Python/NumPy:** 59.68 ms (`17.28x` slower)
- **`sv_qft18` (18q SV, 1c, `#1` across all 6 languages):**
  - **Alien (`-O2`):** **23.41 ms** (`#1`)
  - **C (`-O3 native`):** 25.31 ms (`1.08x` slower than Alien)
  - **Rust (`-O3 native`):** 29.50 ms (`1.26x` slower)
  - **Go (`v3`):** 34.96 ms (`1.49x` slower)
  - **Node (V8):** 44.61 ms (`1.91x` slower)
  - **Python/NumPy:** 138.63 ms (`5.92x` slower)
- **`sv_qft18_8c` (18q SV, 8c, beats Rust, near-tie with C; Active WIP vs Go):**
  - **Alien (`-O2`):** 14.59 ms (beats Rust `16.38 ms`, near-tie with C `14.64 ms` [`1.003x`, no per-round samples in JSON]; trails Go `12.26 ms`)
- **`stab_512` (512q CHP, 1c, Active WIP vs C/Rust):**
  - **Alien (`-O2`):** 5.51 ms (beats Go `5.93 ms`, Node `11.30 ms`, Python `124.80 ms`; C `4.01 ms`, Rust `4.20 ms`)

### Optimization Summary and Active WIP

- **`dm_noisy6` (`#1`, `3.45 ms`):** Unified `2*d2` real/imaginary buffer (`lib/quantum_dm.aln`) enabled zero-copy single-pass in-place `Rz`, 8-lane two-latch `Ry` and off-diagonal noise scaling, zero-spill 5-GPR noise kernels, and flat single-call L1d-resident CNOT column swaps, beating C `-O3 -march=native` with bit-exact checksum parity (`1000000:18829:110408:9882`).
- **`sv_qft18` (`#1`, `23.41 ms`):** L1d-blocked AVX2 QFT butterfly kernels (`lib/quantum_sv_kern.aln`) beat C (`25.31 ms`), Rust (`29.50 ms`), Go, Node, and Python with exact checksum parity (`1000000:-2492012:1149861:79729`).
- **`sv_qft18_8c` / `stab_512` (Active WIP):** `sv_qft18_8c` now beats Rust (`14.59` vs `16.38 ms`) and sits in a near-tie with C (`14.64 ms`, `1.003x`); closing the remaining gap vs Go (`12.26 ms`) on `pmap-vec` synchronization and closing `stab_512` vs C/Rust remain Active WIP.

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
