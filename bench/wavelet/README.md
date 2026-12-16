# Pure Wavelet Analysis Benchmark (6 Languages)

Head-to-head comparison of Alien's zero-C-dependency pure wavelet engine (`wavelet_filters`, `wavelet_dwt`, `wavelet_2d`) against C (`gcc -O3 -march=native`), Rust (`rustc -C opt-level=3 -C target-cpu=native`), Go, Node.js V8, and Python/NumPy on identical binary inputs and exact quantized checksums.

## Workloads

1. **`dwt1d`:** 1D 6-level Daubechies-4 (`db4`) DWT + IDWT round-trip with `'symmetric` boundary extension on `1,048,576` `f64` samples.
2. **`cdf97_2d` / `cdf97_2d_8c`:** 2D 4-level separable JPEG2000 CDF 9/7 lifting DWT + IDWT round-trip on a `1024 x 1024` `f64` image, single-core (`1c`) and 8-core (`8c`, Alien `pmap-vec`, C `pthreads`, Rust `std::thread::scope`, Go goroutines).
3. **`cwt_morlet` / `cwt_morlet_8c`:** 64-scale complex Morlet (`omega0 = 6.0`, logarithmically spaced scales `[2.0 .. 128.0]`) FFT-accelerated CWT scalogram on `16,384` `f64` samples, single-core (`1c`) and 8-core (`8c`).

## Reproduction

```bash
PATH="$PWD/build:$PATH" ./bench/wavelet/run.aln --rounds 5 --reps 3 --cpu 24 --cpu8 24 --out-json bench/wavelet/results.json
```

Optional environment overrides (when a system has multiple toolchains):
- `ALIEN_PYTHON_BIN`: path to a Python 3 interpreter with NumPy installed.
- `ALIEN_NODE_BIN`: path to the Node.js binary.
- `ALIEN_CC`: C compiler for the performance build (`gcc` / `clang`).
- `ALIEN_SANITIZER_CC`: C compiler for the ASan + UBSan + LSan verification build (`clang` / `gcc`).

The harness pins single-core runs to `--cpu` and 8-core runs to 8 CPUs starting at `--cpu8`, interleaves language arms per round, logs `uptime` before and after, runs the C arm under `-fsanitize=address,undefined` when a sanitizer-capable compiler is provided, and asserts exact quantized checksum parity plus `< 1e-11` maximum relative L2 difference against Alien on every workload.

## Algorithmic Notes

- **`dwt1d` and `cdf97_2d` / `cdf97_2d_8c`:** all compiled/JIT arms run the same 6-level orthogonal `db4` DWT/IDWT and 4-level separable CDF 9/7 lifting scheme with symmetric boundary extension. Alien executes single-buffer in-place multi-level passes (with flat 256-bit AVX2 column strips and a 1-barrier 4-row-halo `pmap-vec` split on Level 0 for `cdf97_2d_8c`).
- **`cwt_morlet` / `cwt_morlet_8c`:** all five compiled/JIT arms compute the same 64-scale analytic Morlet wavelet spectrum with band-pruned 32-step refreshed Gaussian evaluation and radix-4 IFFTs, while Python uses vectorized NumPy/PocketFFT. Alien's `wavelet_2d` additionally applies 4-step Stockham factorization plus exact band-limited and half-pruned IFFT stage pruning for narrow high-scale spectra (`k-hi < m/16`, `k-hi < m/4`, and upper-half zero-bin skipping before entering radix-4 butterfly stages) plus strided scale scheduling across `pmap-vec` workers, whereas C, Rust, Go, and Node run the full unpruned radix-4 IFFT on every scale.

## Latest Results (`bench/wavelet/results.json`)

Measured on an AMD EPYC-Genoa host (`rounds = 5`, `reps = 3`, load average `18.49 -> 18.83`; `sanitizers` recorded `[SKIP] no compiler links -fsanitize=address,undefined` on this run because `ALIEN_SANITIZER_CC` was unset). Ratios are each language's median time over Alien's (above `1.00x` means Alien is faster). Alien holds **2/3 outright `#1` plus 1 near-tie (`+1.7%`) on matched algorithms** (`cdf97_2d`, `cdf97_2d_8c`; `dwt1d` within `1.7%` of Rust while leading C by `1.70x`), plus `#1` on `cwt_morlet` 1c via the disclosed 4-step Stockham factorization and band-limited/half-pruned IFFT pruning:

- **`dwt1d` (1M, 6-lv `db4`, median ms, `+1.7%` near-tie vs Rust; beats C/Go/Python/Node):**
  - **Rust:** 6.22 (`0.98x`)
  - **Alien `-O2`:** **6.33**
  - **C `-O3`:** 10.77 (`1.70x`)
  - **Go:** 13.07 (`2.06x`)
  - **Python/NumPy:** 26.66 (`4.21x`)
  - **Node V8:** 30.52 (`4.82x`)
- **`cdf97_2d` (`1024x1024`, 1c, median ms, Alien `#1`):**
  - **Alien `-O2`:** **8.54**
  - **Rust:** 14.37 (`1.68x`)
  - **C `-O3`:** 15.50 (`1.81x`)
  - **Go:** 25.22 (`2.95x`)
  - **Node V8:** 43.43 (`5.08x`)
  - **Python/NumPy:** 62.89 (`7.36x`)
- **`cdf97_2d_8c` (`1024x1024`, 8c, median ms, Alien `#1`):**
  - **Alien `-O2`:** **11.96**
  - **Go:** 14.98 (`1.25x`)
  - **C `-O3`:** 15.89 (`1.33x`)
  - **Rust:** 19.79 (`1.65x`)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a
- **`cwt_morlet` (64x16k, 1c, median ms, Alien `#1` with disclosed band-limited IFFT stage pruning):**
  - **Alien `-O2`:** **12.96**
  - **C `-O3`:** 17.73 (`1.37x`)
  - **Rust:** 20.26 (`1.56x`)
  - **Python/NumPy:** 22.02 (`1.70x`)
  - **Go:** 23.87 (`1.84x`)
  - **Node V8:** 26.97 (`2.08x`)
- **`cwt_morlet_8c` (64x16k, 8c, median ms, `Active WIP (optimization in progress)`):**
  - **C `-O3`:** 5.95 (`0.88x`)
  - **Rust:** 6.03 (`0.89x`)
  - **Alien `-O2`:** **6.79**
  - **Go:** 7.29 (`1.07x`)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a

## Parity & JSON Schema Transparency

- `bench/wavelet/results.json` currently records per-workload medians, `rounds`, `reps`, `load`, and sanitizer status without raw per-round samples, tool versions, or checksum fields. Note also that `run.aln` writes `results.json` regardless of whether parity passed and only gates its exit status on parity, so verified checksum/L2 parity depends on `run.aln` exiting 0.

## Open Optimization Work (`Active WIP`)

- **8-core `pmap-vec` slab reuse and GC pressure (`cwt_morlet_8c`):** Alien leads `cdf97_2d` (`1.68x` Rust / `1.81x` C), `cdf97_2d_8c` (`1.25x` Go / `1.33x` C / `1.65x` Rust), and `cwt_morlet` 1c (`1.37x` C / `1.56x` Rust with disclosed IFFT stage pruning), with `dwt1d` within `+1.7%` of Rust (`1.70x` C); `cwt_morlet_8c` (`6.79` vs `5.95 ms` C / `6.03 ms` Rust, beating Go `7.29 ms`) remains `Active WIP (optimization in progress)` targeting bounded large-slab reuse across `pmap-vec` workers.
