# Tomography benchmark

Run from the repository root with `PATH="$PWD/build:$PATH" ./bench/tomo_radon/run.aln --out-json bench/tomo_radon/results.json`. The runner needs GCC, Clang with ASan/UBSan/LSan, Rust, Go, Node, Python with NumPy, `taskset`, and `uptime`. Set `ALIEN_BENCH_CPU` to an available isolated logical CPU. Tool paths can be overridden with `ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.

- `forward`: one checked Siddon CSR projection of a 128×128 image, 180 views, 185 detectors.
- `fbp`: one 128×128 reconstruction from the same 180×185 geometry, a Ram-Lak impulse, a zero-padded 512-point FFT, and linear detector interpolation.
- `mlem`: 20 full-batch EM updates from an all-ones seed, including sensitivity calculation, on a 64×64 grid with 90 views and 95 detectors.

All arms use binary64 arithmetic and the same fixture formula, viewport, rays, update and quantization. Sparse-plan construction and observed-data generation are untimed. The foreign arms load a common, independently generated little-endian CSR fixture; Alien constructs its own from the geometry. C, Rust, Go, Node, and Alien check each CSR coefficient in the same pass that multiplies it. NumPy validates its read-only plan on load and uses `bincount` in the same coefficient order. All arms use real FFTs; the scalar baselines explicitly pack even and odd lanes into a 256-point complex kernel, using radix-2 butterflies. Alien uses its packed real FFT, and NumPy uses its real FFT API. The checksum hashes every quantized lane (`floor(x*8192 + 0.5)`) in output order with a wrapping 32-bit reduction. Process startup, interpreter warmup, fixture I/O and checksum are untimed. The runner checks all six checksums, runs the C reference under sanitizers, and records pinned-core samples, versions and host load in [`results.json`](results.json).

## Latest Verified Results (2/3 `#1` + 1 Active WIP)

- **Pinned CPU 60 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean; all 18 arms `med/min <= 1.040`, max Alien `1.023`; `1.21x` equal-suite geomean vs best native):**
  - **`fbp` (`#1` overall):** Alien **4.57 ms** (**2.51x** faster than C `11.47 ms`, **3.18x** Rust `14.51 ms`, **5.64x** Python/NumPy `25.78 ms`, **5.68x** Node `25.93 ms`, **6.86x** Go `31.32 ms`).
  - **`mlem` (`#1` overall):** Alien **13.81 ms** (**1.42x** faster than C `19.57 ms`, **2.65x** Rust `36.65 ms`, **3.73x** Go `51.43 ms`, **5.36x** Node `74.00 ms`, **6.83x** Python/NumPy `94.25 ms`).
  - **`forward` (Active WIP):** Alien **9.00 ms** (beats Go `10.13 ms` [**1.13x**], Node `11.48 ms` [**1.27x**], and Python/NumPy `44.59 ms` [**4.95x**]; regressed from `3.57 ms` and trails C `4.43 ms` and Rust `7.54 ms`, Active WIP).
