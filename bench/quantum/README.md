# Quantum Circuit Simulator 6-Language Benchmark (`bench/quantum/`)

Apples-to-apples benchmark comparing Alien's pure zero-dependency quantum simulation suite (`lib/exp/quantum_sv.aln`, `lib/exp/quantum_dm.aln`, `lib/exp/quantum_stab.aln`, compiled with `-O2 --strict-types --caps none`) against C (`clang`/`gcc -O3 -march=native -ffp-contract=fast`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go (`GOAMD64=v3`), warmed Node.js (V8), and Python/NumPy.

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

| Workload (median ms) | Alien (`-O2`) | C (`-O3 native`) | Rust (`-O3 native`) | Go (`v3`) | Node (V8) | Python/NumPy |
|---|---|---|---|---|---|---|
| `sv_qft18` (18q SV, 1c) | 60.60 | 19.15 | 23.69 | 25.11 | 35.00 | 109.20 |
| `sv_qft18_8c` (18q SV, 8c) | 19.03 | 10.76 | 12.73 | 9.42 | n/a | n/a |
| `stab_512` (512q CHP, 1c) | 10.42 | 3.28 | 3.65 | 5.00 | 8.38 | 98.12 |
| `dm_noisy6` (6q noisy DM, 1c) | 8.68 | 2.95 | 4.60 | 5.70 | 7.40 | 48.45 |

All 6 languages match on every quantized checksum (`QUANTUM_BENCH_OK`).
