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

Recorded across 5 interleaved rotated rounds x 3 inner reps with CPU pinning (`taskset -c 2` for 1c, `taskset -c 8-15` for 8c; Go runs with `GOMAXPROCS=1` for 1c and `GOMAXPROCS=8` for 8c). The C baseline is additionally verified clean under `-fsanitize=address,undefined` (ASan + UBSan + LSan) across all four workloads.

- **`sv_qft18` (18q SV, 1c):**
  - **Alien (`-O2`):** 60.60
  - **C (`-O3 native`):** 19.15
  - **Rust (`-O3 native`):** 23.69
  - **Go (`v3`):** 25.11
  - **Node (V8):** 35.00
  - **Python/NumPy:** 109.20
- **`sv_qft18_8c` (18q SV, 8c):**
  - **Alien (`-O2`):** 19.03
  - **C (`-O3 native`):** 10.76
  - **Rust (`-O3 native`):** 12.73
  - **Go (`v3`):** 9.42
  - **Node (V8):** n/a
  - **Python/NumPy:** n/a
- **`stab_512` (512q CHP, 1c):**
  - **Alien (`-O2`):** 10.42
  - **C (`-O3 native`):** 3.28
  - **Rust (`-O3 native`):** 3.65
  - **Go (`v3`):** 5.00
  - **Node (V8):** 8.38
  - **Python/NumPy:** 98.12
- **`dm_noisy6` (6q noisy DM, 1c):**
  - **Alien (`-O2`):** 8.68
  - **C (`-O3 native`):** 2.95
  - **Rust (`-O3 native`):** 4.60
  - **Go (`v3`):** 5.70
  - **Node (V8):** 7.40
  - **Python/NumPy:** 48.45

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
