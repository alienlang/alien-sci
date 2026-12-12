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

Recorded across 5 interleaved rotated rounds x 15 inner reps with CPU pinning (`taskset -c 16` for 1c, `taskset -c 16-23` for 8c; Go runs with `GOMAXPROCS=1` for 1c and `GOMAXPROCS=8` for 8c; GCC 15.2.1, rustc 1.100.1, go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5). The C baseline passed ASan+UBSan+LSan under `clang 21.1.0` across all four workloads.

- **`dm_noisy6` (6q noisy DM, 1c, `#1` across all 6 languages!):**
  - **Alien (`-O2`):** 3.55 ms (`#1`!)
  - **C (`-O3 native`):** 3.67 ms (`1.03x` slower than Alien)
  - **Rust (`-O3 native`):** 5.81 ms (`1.64x` slower)
  - **Go (`v3`):** 6.38 ms (`1.80x` slower)
  - **Node (V8):** 9.67 ms (`2.72x` slower)
  - **Python/NumPy:** 56.39 ms (`15.89x` slower)
- **`stab_512` (512q CHP, 1c, Active WIP vs C/Rust):**
  - **Alien (`-O2`):** 5.17 ms (beats Go `5.89 ms`, Node `11.24 ms`, Python `111.42 ms`; C `3.78 ms`, Rust `4.34 ms`)
- **`sv_qft18` (18q SV, 1c, Active WIP vs C/Rust/Go/Node):**
  - **Alien (`-O2`):** 46.35 ms (beats Python `134.91 ms`; C `21.54 ms`, Rust `29.18 ms`, Go `39.38 ms`, Node `43.76 ms`)
- **`sv_qft18_8c` (18q SV, 8c, Active WIP vs C/Go/Rust):**
  - **Alien (`-O2`):** 19.74 ms (C `11.80 ms`, Go `12.02 ms`, Rust `15.30 ms`)

### Optimization Summary and Active WIP

- **`dm_noisy6` (`#1`, `4.08 -> 3.55 ms`):** Unified `2*d2` real/imaginary buffer (`lib/quantum_dm.aln`) enabled zero-copy single-pass in-place `Rz` (`dm-diag-phase-ip!`), 8-lane two-latch `Ry` (`dm-rot8-oop-body`) and off-diagonal noise scaling (`scale8-s8/s16/s32!`), zero-spill 5-GPR `depol-s2!`/`ampdamp-s2!`, and flat single-call L1d-resident CNOT column swaps (`swap-s8!/s16!/s32!/s1-hi32!`), beating GCC 15.2.1 `-O3 -march=native` C with bit-exact checksum parity (`1000000:18829:110408:9882`).
- **`sv_qft18` / `stab_512` (Active WIP):** Remaining headroom vs C/Rust is multi-qubit `pmap-vec` synchronization overhead on 8c and 256-bit AVX2 SLP vectorization of interleaved complex butterflies (`quantum_sv.aln`) and word-packed XOR sweeps (`quantum_stab.aln`).

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
