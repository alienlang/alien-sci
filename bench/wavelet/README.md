# Pure Wavelet Analysis Benchmark (6 Languages)

Head-to-head comparison of Alien's zero-C-dependency pure wavelet engine (`wavelet_filters`, `wavelet_dwt`, `wavelet_2d`) against C (`-O3 -march=native`), Rust (`-C opt-level=3 -C target-cpu=native`), Go, Node.js V8, and Python/NumPy on identical binary inputs and exact quantized checksums.

## Workloads

1. **`dwt1d`**: 1D 6-level Daubechies-4 (`db4`) DWT + IDWT round-trip with `'symmetric` boundary extension on `1,048,576` `f64` samples (`3` reps per round).
2. **`cdf97_2d` / `cdf97_2d_8c`**: 2D 4-level separable JPEG2000 CDF 9/7 lifting DWT + IDWT round-trip on a `1024 x 1024` `f64` image, single-core (`1c`) and 8-core (`8c`, Alien `pmap-vec`, C `pthreads`, Rust `std::thread::scope`, Go goroutines).
3. **`cwt_morlet` / `cwt_morlet_8c`**: 64-scale complex Morlet (`omega0 = 6.0`, logarithmically spaced scales `[2.0 .. 128.0]`) FFT-accelerated CWT scalogram on `16,384` `f64` samples, single-core (`1c`) and 8-core (`8c`).

## Reproduction

```bash
PATH="$PWD/build:$PATH" ./bench/wavelet/run.aln --rounds 5 --reps 3 --out-json bench/wavelet/results.json
```

Optional environment overrides (when a system has multiple toolchains or telemetry wrappers):
- `ALIEN_PYTHON_BIN`: path to a Python 3 interpreter with NumPy installed.
- `ALIEN_NODE_BIN`: path to the Node.js binary.
- `ALIEN_CC`: C compiler for the performance build (`gcc` / `clang`).
- `ALIEN_SANITIZER_CC`: C compiler for the ASan + UBSan + LSan verification build (`clang.par` / `clang` / `gcc`).

The harness pins single-core runs to one CPU (`taskset -c 2`) and 8-core runs to eight CPUs (`taskset -c 8-15`), interleaves language arms per round, logs `uptime` before and after, verifies the C arm under `-fsanitize=address,undefined` (with leak detection enabled), and asserts exact quantized checksum parity plus `< 1e-11` maximum relative L2 difference against Alien on every workload.

## Latest Results (`bench/wavelet/results.json`)

Measured with `rounds = 5`, `reps = 3`, pinned 1c (`CPU 2`) / 8c (`CPUs 8-15`), `uptime` load `36.41 -> 35.98` on 192 vCPUs. All five compiled/JIT arms (Alien, C, Rust, Go, Node) run the identical apples-to-apples algorithm on every workload (including the same band-pruned 32-step refreshed Gaussian recurrence and analytic-spectrum Radix-4 IFFT on `cwt_morlet`); Python uses vectorized NumPy/pocketfft. C arm under ASan + UBSan + LSan: **clean** on all 5 workloads.

- **`dwt1d` (1M, 6-lv `db4`):**
  - **Alien `-O2`:** **14.81**
  - **C `-O3`:** 8.69 (0.59x)
  - **Rust:** 4.78 (0.32x)
  - **Go:** 11.85 (0.80x)
  - **Node V8:** 24.13 (1.63x)
  - **Python/NumPy:** 19.11 (1.29x)
- **`cdf97_2d` (`1024x1024`, 1c):**
  - **Alien `-O2`:** **31.70**
  - **C `-O3`:** 12.48 (0.39x)
  - **Rust:** 11.82 (0.37x)
  - **Go:** 20.06 (0.63x)
  - **Node V8:** 33.63 (1.06x)
  - **Python/NumPy:** 53.94 (1.70x)
- **`cdf97_2d_8c` (`1024x1024`, 8c):**
  - **Alien `-O2`:** **26.03**
  - **C `-O3`:** 11.56 (0.44x)
  - **Rust:** 12.07 (0.46x)
  - **Go:** 13.22 (0.51x)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a
- **`cwt_morlet` (64x16k, 1c):**
  - **Alien `-O2`:** **29.19**
  - **C `-O3`:** 11.71 (0.40x)
  - **Rust:** 13.96 (0.48x)
  - **Go:** 15.54 (0.53x)
  - **Node V8:** 20.89 (0.72x)
  - **Python/NumPy:** 14.85 (0.51x)
- **`cwt_morlet_8c` (64x16k, 8c):**
  - **Alien `-O2`:** **12.29**
  - **C `-O3`:** 3.86 (0.31x)
  - **Rust:** 4.71 (0.38x)
  - **Go:** 5.25 (0.43x)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a

Cross-language parity vs Alien (exact quantized checksums across all 6 arms):
- `dwt1d`: `q = -43604`, max rel err `5.96e-17` (C/Rust/Go/Node), `6.56e-16` (Python/NumPy)
- `cdf97_2d` / `cdf97_2d_8c`: `q = 32760`, max rel err `8.70e-16` (all arms)
- `cwt_morlet` / `cwt_morlet_8c`: `q = 39930`, max rel err `6.47e-16` (Node), `6.75e-16` (C/Rust), `8.16e-16` (Go), `1.01e-14` (Python/NumPy)
