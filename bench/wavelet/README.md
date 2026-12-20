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

Measured on an AMD EPYC-Genoa host pinned to 1c CPU `134` and 8c CPUs `128-135` (`rounds = 7`, `reps = 3`, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 `sanitizers = clean (ASan + UBSan + LSan, every workload)`, load average `8.90 -> 9.07`, exact parity verified `WAVELET_BENCH_OK` with max rel err `<= 1.13e-14`). Ratios are each language's median time over Alien's (above `1.00x` means Alien is faster). Alien leads `cdf97_2d` 1c and `cwt_morlet` 1c (`1.07x` equal-suite geomean vs best native / `1.27x` vs C / `1.21x` vs Rust):

- **`dwt1d` (1M, 6-lv `db4`, median ms, Active WIP vs Rust; beats C/Go):**
  - **Rust:** 6.49 (`0.97x`)
  - **Alien `-O2`:** **6.70**
  - **C `-O3`:** 10.90 (`1.63x`)
  - **Go:** 13.32 (`1.99x`)
  - **Python/NumPy:** 29.49 (`4.40x`)
  - **Node V8:** 31.77 (`4.74x`)
- **`cdf97_2d` (`1024x1024`, 1c, median ms, Alien `#1`):**
  - **Alien `-O2`:** **10.20**
  - **Rust:** 15.51 (`1.52x`)
  - **C `-O3`:** 17.48 (`1.71x`)
  - **Go:** 27.25 (`2.67x`)
  - **Node V8:** 45.12 (`4.42x`)
  - **Python/NumPy:** 81.69 (`8.01x`)
- **`cdf97_2d_8c` (`1024x1024`, 8c, median ms, Active WIP vs Rust; beats Go/C):**
  - **Rust:** 12.12 (`0.91x`)
  - **Alien `-O2`:** **13.31**
  - **Go:** 14.34 (`1.08x`)
  - **C `-O3`:** 14.93 (`1.12x`)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a
- **`cwt_morlet` (64x16k, 1c, median ms, Alien `#1` with disclosed band-limited IFFT stage pruning):**
  - **Alien `-O2`:** **9.31**
  - **C `-O3`:** 15.70 (`1.69x`)
  - **Rust:** 20.57 (`2.21x`)
  - **Go:** 24.33 (`2.61x`)
  - **Python/NumPy:** 25.21 (`2.71x`)
  - **Node V8:** 28.30 (`3.04x`)
- **`cwt_morlet_8c` (64x16k, 8c, median ms, `Active WIP (optimization in progress)`):**
  - **C `-O3`:** 4.65 (`0.62x`)
  - **Rust:** 6.63 (`0.89x`)
  - **Go:** 7.29 (`0.98x`)
  - **Alien `-O2`:** **7.45**
  - **Node V8:** n/a
  - **Python/NumPy:** n/a

## Parity & JSON Schema Transparency

- `bench/wavelet/results.json` currently records per-workload medians, `rounds`, `reps`, `load`, and sanitizer status without raw per-round samples, tool versions, or checksum fields. Note also that `run.aln` writes `results.json` regardless of whether parity passed and only gates its exit status on parity, so verified checksum/L2 parity depends on `run.aln` exiting 0.

## Open Optimization Work (`Active WIP`)

- **8-core `pmap-vec` slab reuse and GC pressure (`cwt_morlet_8c`, `cdf97_2d_8c`, `dwt1d`):** Alien leads `cdf97_2d` (`1.52x` Rust / `1.71x` C) and `cwt_morlet` 1c (`1.69x` C / `2.21x` Rust with disclosed IFFT stage pruning), while `dwt1d` (`6.70` vs Rust `6.49 ms`), `cdf97_2d_8c` (`13.31` vs Rust `12.12 ms`), and `cwt_morlet_8c` (`7.45` vs C `4.65` / Rust `6.63` / Go `7.29 ms`) remain `Active WIP (optimization in progress)` targeting bounded large-slab reuse across `pmap-vec` workers.
