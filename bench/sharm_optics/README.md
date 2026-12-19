# Spherical harmonics and thin-film optics benchmark

From the repository root, run `PATH="$PWD/build:$PATH" ./bench/sharm_optics/run.aln <scratch-parent> <cpu-index> [samples] [out-json]`. The runner needs GCC, Clang with ASan/UBSan/LSan, Rust, Go, Node.js, Python 3.9+ with NumPy, `taskset`, `timeout`, and `uptime`. Override tools with `SHARM_CC`, `SHARM_CLANG`, `SHARM_RUSTC`, `SHARM_GO`, `SHARM_NODE`, or `SHARM_PYTHON`. It writes [raw samples and medians](results.json) only after all six arms and the Clang sanitizer build agree on the three output checksums.

- **SHT:** 20 forward/inverse pairs with `L=64` on 65 Gauss-Legendre latitudes and 128 equally spaced longitudes. Both coefficients at `m=+/-64` are zero because 128 longitudes cannot distinguish both Nyquist modes. Each direction includes Gauss-Legendre construction, the normalized latitude recurrence, and its separable direct longitude DFT. The checksum covers both the samples and recovered coefficients.
- **Rotation:** 20 active ZYZ rotations with `L=32`, advancing each Wigner matrix by two maximum-spin Clebsch-Gordan steps per integer degree and applying complex phase factors to real-basis coefficients.
- **Optics:** 40 alternating quarter-wave dielectric layers, 2,000 wavelengths, both polarizations. All arms apply the scaled Abeles matrix backward through the stack and report complex amplitudes, fluxes, phase, and spectral phase differences. The foreign arms use the lossless specialization of the propagation formula because the fixture is all dielectric. The Alien arm calls the production library and includes its validation and error-handling overhead.

The foreign baselines share typed scalar loops in [`kernels.py`](kernels.py). Python executes those loops on binary64 NumPy arrays; [`emit_arms.py`](emit_arms.py) translates them to C, Rust, Go and JavaScript without changing the loop structure. This is not a comparison against optimized NumPy BLAS, SHTns, or FFT libraries. Native math libraries may round differently from Alien's pure math; all arms quantize output lanes to `1e-6` before hashing into a 32-bit checksum (JavaScript uses `Math.imul`, not `BigInt`).

The runner pins one logical CPU, rotates the language order, and excludes warmups, compilation and process startup. Timed regions include hashing. C uses `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, Go `GOAMD64=v3`, and Alien `-O2`. Node is warmed within each process. Host load is recorded before and after every sample round.

## Latest Verified Results (`results.json`, CPU 16, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All compiled & Python arms `med/min <= 1.033` (max Alien `1.012`; Node V8 JIT jitter `1.222`/`1.700`/`1.485` disclosed), exact 6-language checksum parity (`4259268945`, `2040548403`, `2976001218`), `3.31x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **SHT (`L=64`, 20 pairs, `#1` overall):** Alien **26.90 ms** (**4.01x** vs Rust `107.89 ms`, **4.24x** C `114.02 ms`, **4.56x** Go `122.73 ms`, **7.56x** Node `203.51 ms`, **570.10x** Python/NumPy `15,338.13 ms`).
- **Wigner Rotation (`L=32`, 20 rotations, `#1` overall):** Alien **2.23 ms** (**2.56x** vs C `5.70 ms`, **3.59x** Rust `7.99 ms`, **5.17x** Go `11.50 ms`, **19.31x** Node `42.99 ms`, **1,499.07x** Python/NumPy `3,338.17 ms`).
- **Thin-Film Optics (40 layers, 2,000 wavelengths, `#1` overall):** Alien **1.05 ms** (**3.53x** vs C `3.72 ms`, **4.43x** Rust `4.67 ms`, **6.05x** Go `6.37 ms`, **12.38x** Node `13.03 ms`, **123.24x** Python/NumPy `129.77 ms`).
