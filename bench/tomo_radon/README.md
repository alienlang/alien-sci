# Tomography benchmark

Run from the repository root with `PATH="$PWD/build:$PATH" ./bench/tomo_radon/run.aln --out-json bench/tomo_radon/results.json`. The runner needs GCC, Clang with ASan/UBSan/LSan, Rust, Go, Node, Python with NumPy, `taskset`, and `uptime`. Set `ALIEN_BENCH_CPU` to an available isolated logical CPU. Tool paths can be overridden with `ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`.

- `forward`: one checked Siddon CSR projection of a 128×128 image, 180 views, 185 detectors.
- `fbp`: one 128×128 reconstruction from the same 180×185 geometry, a Ram-Lak impulse, a zero-padded 512-point FFT, and linear detector interpolation.
- `mlem`: 20 full-batch EM updates from an all-ones seed, including sensitivity calculation, on a 64×64 grid with 90 views and 95 detectors.

All arms use binary64 arithmetic and the same fixture formula, viewport, rays, update and quantization. Sparse-plan construction and observed-data generation are untimed. The foreign arms load a common, independently generated little-endian CSR fixture; Alien constructs its own from the geometry. C, Rust, Go, Node, and Alien check each CSR coefficient in the same pass that multiplies it. NumPy validates its read-only plan on load and uses `bincount` in the same coefficient order. All arms use real FFTs; the scalar baselines explicitly pack even and odd lanes into a 256-point complex kernel, using radix-2 butterflies. Alien uses its packed real FFT, and NumPy uses its real FFT API. The checksum hashes every quantized lane (`floor(x*8192 + 0.5)`) in output order with a wrapping 32-bit reduction. Process startup, interpreter warmup, fixture I/O and checksum are untimed. The runner checks all six checksums, runs the C reference under sanitizers, and records pinned-core samples, versions and host load in [`results.json`](results.json).

## Latest Results & Open Compiler Optimization Opportunities

- **Pinned CPU 0 medians ([`results.json`](results.json), 5 rounds, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean):**
  - **`fbp` (#1 overall):** Alien `10.00 ms` (beats C `13.02 ms`, Rust `16.98 ms`, Python/NumPy `28.11 ms`, Node `30.37 ms`, Go `32.89 ms`).
  - **`forward` (Active WIP):** Alien `5.50 ms` (beats Rust `8.61 ms`, Go `12.34 ms`, Node `14.53 ms`, Python/NumPy `48.26 ms`; trails C `5.13 ms`).
  - **`mlem` (Active WIP):** Alien `24.63 ms` (beats Rust `42.91 ms` by 1.74x, Go `61.45 ms` by 2.49x, Node `83.59 ms`, Python/NumPy `101.06 ms`; within 4.3% of C `23.61 ms`). Single-tier `cnt` dispatch in `em-fused-rows!`, 2-wide unrolled `fast-dot-tail`/`fast-add-tail!`, 4-wide `zero-f64!`, and hoisted `valid-sens4!` preserved exact bit parity.
- **Disassembly & `perf` breakdown (`mlem`):** `perf annotate` on `tomo_iter/fast-add8!` (35.7% of MLEM) shows 31% of scatter cycles spent on per-store `test %rax; mov $1, %eax` writable-check probes and `out.len` reloads across the 8 chained `f64-vec-set` updates; hoisting a single loop-invariant writable/length proof for unique `!f64-vec` scatter loops remains an open compiler opportunity to overtake GCC `-O3` on `mlem`.
