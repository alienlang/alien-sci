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

The harness pins single-core runs to `--cpu` (`taskset -c 24`) and 8-core runs to 8 CPUs starting at `--cpu8` (`taskset -c 24-31`), interleaves language arms per round, logs `uptime` before and after, verifies the C arm under `-fsanitize=address,undefined` (with leak detection enabled), and asserts exact quantized checksum parity plus `< 1e-11` maximum relative L2 difference against Alien on every workload.

## Algorithmic Notes

- **`dwt1d` and `cdf97_2d` / `cdf97_2d_8c`:** all compiled/JIT arms run the same 6-level orthogonal `db4` DWT/IDWT and 4-level separable CDF 9/7 lifting scheme with symmetric boundary extension. Alien executes single-buffer in-place multi-level passes (with flat 256-bit AVX2 column strips and a 1-barrier 4-row-halo `pmap-vec` split on Level 0 for `cdf97_2d_8c`).
- **`cwt_morlet` / `cwt_morlet_8c`:** all five compiled/JIT arms compute the same 64-scale analytic Morlet wavelet spectrum with band-pruned 32-step refreshed Gaussian evaluation and radix-4 IFFTs, while Python uses vectorized NumPy/PocketFFT. Alien's `wavelet_2d` additionally applies exact band-limited IFFT stage pruning for narrow high-scale spectra (`k-hi < m/16` and `k-hi < m/4`, where zero frequency bins are skipped analytically before entering the radix-4 butterfly stages) and strided scale scheduling across `pmap-vec` workers, whereas C, Rust, Go, and Node run the full unpruned radix-4 IFFT on every scale.

## Latest Results (`bench/wavelet/results.json`)

Measured on an AMD EPYC-Genoa host (`rounds = 5`, `reps = 3`, pinned 1c CPU 24 and 8c CPUs 24-31, load average `25.90 -> 24.74`). Tools: GCC 15.2.1, rustc 1.100.1, Go 1.27.3, Node 24.19.0, Python 3.14 with NumPy 2.5.5. Ratios are each language's median time over Alien's (above 1.00x means Alien is faster). C arm under ASan + UBSan + LSan: **clean** on all 5 workloads.

- **`dwt1d` (1M, 6-lv `db4`, median ms):**
  - **Alien `-O2`:** 11.42
  - **C `-O3`:** 10.79 (0.94x)
  - **Rust:** 6.28 (0.55x)
  - **Go:** 11.99 (1.05x)
  - **Node V8:** 31.69 (2.78x)
  - **Python/NumPy:** 27.01 (2.37x)
- **`cdf97_2d` (`1024x1024`, 1c, median ms, Alien #1):**
  - **Alien `-O2`:** 12.52
  - **C `-O3`:** 16.44 (1.31x)
  - **Rust:** 14.88 (1.19x)
  - **Go:** 25.09 (2.00x)
  - **Node V8:** 43.36 (3.46x)
  - **Python/NumPy:** 71.91 (5.74x)
- **`cdf97_2d_8c` (`1024x1024`, 8c, median ms):**
  - **Alien `-O2`:** 22.03
  - **C `-O3`:** 15.09 (0.68x)
  - **Rust:** 14.56 (0.66x)
  - **Go:** 14.74 (0.67x)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a
- **`cwt_morlet` (64x16k, 1c, median ms, Alien fastest by 1.02x vs C with band-limited stage pruning):**
  - **Alien `-O2`:** 17.70
  - **C `-O3`:** 18.00 (1.02x)
  - **Rust:** 20.49 (1.16x)
  - **Go:** 23.60 (1.33x)
  - **Node V8:** 26.26 (1.48x)
  - **Python/NumPy:** 23.47 (1.33x)
- **`cwt_morlet_8c` (64x16k, 8c, median ms):**
  - **Alien `-O2`:** 12.88
  - **C `-O3`:** 7.83 (0.61x)
  - **Rust:** 6.72 (0.52x)
  - **Go:** 9.41 (0.73x)
  - **Node V8:** n/a
  - **Python/NumPy:** n/a

Cross-language parity vs Alien (exact quantized checksums across all 6 arms):
- `dwt1d`: `q = -43604`, max rel err `0.0` (C/Rust/Go/Node), `6.56e-16` (Python/NumPy)
- `cdf97_2d` / `cdf97_2d_8c`: `q = 32760`, max rel err `0.0` (all arms)
- `cwt_morlet` / `cwt_morlet_8c`: `q = 39930`, max rel err `1.13e-15` (C/Rust/Node), `1.27e-15` (Go), `1.08e-14` (Python/NumPy)

## Open Compiler Optimization Opportunities

Alien clearly leads `cdf97_2d` (#1 by 1.19x vs Rust and 1.31x vs C) and edges out C on `cwt_morlet` (17.70 ms vs 18.00 ms with band-limited stage pruning), while trailing on `dwt1d` (vs Rust/C) and the two 8-core workloads:

- **Stride-2 de-interleave and interleave vectorization (`dwt1d`)**: `dwt8-avx-ca`/`cd` and `idwt8-avx-even`/`odd` auto-vectorize to 256-bit AVX2, whereas the stride-2 `dwt8-deint-{e,o}` and `idwt8-interleave` passes remain scalar; stride-2 AVX2 shuffle/unpack vectorization in `-O2` would close the gap with Rust (`6.28 ms`) and C (`10.79 ms`).
- **8-core `pmap-vec` return-value cloning and GC pressure (`cdf97_2d_8c`, `cwt_morlet_8c`)**: isolated timing shows `cdf97_2d_8c` compute + merge is `~11.3 ms` and `cwt_morlet_8c` compute + merge is `~6.1 ms`, but cloning 8-16 MiB worker chunks back into the main heap on top of live inputs triggers stop-the-world major GC pauses (`+6-8 ms` per call) that C pthreads, Rust scoped threads, and Go goroutines avoid via direct disjoint-slice writes.
