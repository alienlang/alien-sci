# Tomography benchmark

Run from the repository root with `PATH="$PWD/build:$PATH" ./bench/tomo_radon/run.aln --out-json bench/tomo_radon/results.json`. The runner needs GCC, Clang with ASan/UBSan/LSan, Rust, Go, Node, Python with NumPy, `taskset`, and `uptime`. Set `ALIEN_BENCH_CPU` to an available isolated logical CPU. Tool paths can be overridden with `ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.

- `forward`: one checked Siddon CSR projection of a 128×128 image, 180 views, 185 detectors.
- `fbp`: one 128×128 reconstruction from the same 180×185 geometry, a Ram-Lak impulse, a zero-padded 512-point FFT, and linear detector interpolation.
- `mlem`: 20 full-batch EM updates from an all-ones seed, including sensitivity calculation, on a 64×64 grid with 90 views and 95 detectors.

All arms use binary64 arithmetic and the same fixture formula, viewport, rays, update and quantization. Sparse-plan construction and observed-data generation are untimed. The foreign arms load a common, independently generated little-endian CSR fixture; Alien constructs its own from the geometry. C, Rust, Go, Node, and Alien check each CSR coefficient in the same pass that multiplies it. NumPy validates its read-only plan on load and uses `bincount` in the same coefficient order. All arms use real FFTs; the scalar baselines explicitly pack even and odd lanes into a 256-point complex kernel, using radix-2 butterflies. Alien uses its packed real FFT, and NumPy uses its real FFT API. The checksum hashes every quantized lane (`floor(x*8192 + 0.5)`) in output order with a wrapping 32-bit reduction. Process startup, interpreter warmup, fixture I/O and checksum are untimed. The runner checks all six checksums, runs the C reference under sanitizers, and records pinned-core samples, versions and host load in [`results.json`](results.json).

## Latest Verified Results (3/3 `#1` Clean Sweep)

- **Pinned CPU 38 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean; all 18 arms `med/min <= 1.026`, max Alien `1.020`; `1.61x` equal-suite geomean vs best native):**
  - **`forward` (`#1` overall):** Alien **3.72 ms** (**1.19x** faster than C `4.44 ms`, **2.02x** Rust `7.53 ms`, **2.71x** Go `10.09 ms`, **3.09x** Node `11.51 ms`, **11.85x** Python/NumPy `44.07 ms`).
  - **`fbp` (`#1` overall):** Alien **4.63 ms** (**2.49x** faster than C `11.52 ms`, **3.17x** Rust `14.69 ms`, **5.52x** Python/NumPy `25.57 ms`, **5.60x** Node `25.94 ms`, **6.82x** Go `31.58 ms`).
  - **`mlem` (`#1` overall):** Alien **14.13 ms** (**1.42x** faster than C `20.02 ms`, **2.60x** Rust `36.79 ms`, **3.65x** Go `51.59 ms`, **5.18x** Node `73.25 ms`, **6.63x** Python/NumPy `93.69 ms`).
