# System identification benchmark

Run `./bench/sysid/run.aln` from the repository root after building the native tools. The runner requires GCC, Clang with address/undefined/leak sanitizers, Rust, Go, Node, Python 3.9+ with NumPy, `taskset`, `timeout`, `uptime`, and `sha256sum`. Set `ALIEN_BENCH_CPU` to a CPU in your affinity mask, and optionally set `ALIEN_BENCH_ROUNDS` (default 5). `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` select explicit executable paths.

## Workloads

- **Exact DMD:** 64 channels, 200 snapshot pairs, rank 12. Six pairs of damped latent oscillators are mixed into a redundant observation matrix. The timed pass fits the thin SVD, computes Francis QR poles and unit-norm complex exact modes, least-squares fits the initial amplitudes, and reconstructs 200 complete snapshots.
- **SINDy:** exact Lorenz derivatives at 4,000 seeded state samples. The fit builds all 35 polynomial features through degree four, runs STLSQ (ridge `1e-5`, threshold `0.1`, up to 15 iterations with a stop when the support stabilizes), and debiases on the retained support.
- **Subspace:** four-state, two-input, two-output LTI plant, 400 samples. The timed pass simulates the plant, realizes an ERA model from Markov blocks, identifies a separate N4SID model by oblique projection, and simulates both models.

The Alien arm calls the public identification APIs. The five comparison arms share [`baseline.py`](baseline.py) for the mathematical workload: Householder QR pre-reduction and one-sided Jacobi SVD, real Hessenberg/Francis QR, exact-mode amplitudes, augmented ridge solves, and the same realization steps. [`baseline_emit.py`](baseline_emit.py) emits the C, Rust, Go and JavaScript sources into the temporary build directory. Python uses NumPy packed arrays, dot products and matrix products. The array and floating-point kernels are native to each arm; floating-point operation order and modal basis signs are not required to match.

## Measurement and checks

Every arm gets two in-process warmups. Reported times cover one complete workload, including fixture construction, but exclude startup and compilation. All runs use one pinned logical CPU and one BLAS thread. The runner rotates arm order between samples. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. JavaScript stores float data in `Float64Array`, with `Math.imul` for the 32-bit RNG and digest; it does not use `BigInt`.

The digest folds every reconstructed/output lane or coefficient after five-decimal quantization. The quantizer adds a `1e-6` cushion **in quantized units** at the usual half-unit rounding boundary, so exact dyadic midpoint ties remain stable across FMA and non-FMA kernels. The runner rejects checksum disagreements, nonpositive timings, and diagnostics from the separate strict C11 Clang ASan/UBSan/LSan run. [`results.json`](results.json) records all measurements, medians, checksums, compiler/runtime versions, and uptime before and after the run.

## Latest Results (#1 Overall Across All Three Workloads)

- **Pinned CPU 0 medians ([`results.json`](results.json), 7 rounds, GCC 15.2.1, Rust 1.100.1, Go 1.27.3, Node v24.19.0, Python 3.14.10 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan pass):**
  - **Exact DMD (#1 overall):** Alien `10.52 ms` (beats C `11.41 ms`, Rust `12.66 ms`, Go `20.79 ms`, Node `38.94 ms`, Python/NumPy `688.74 ms`).
  - **SINDy (#1 overall):** Alien `6.19 ms` (beats Rust `40.26 ms` by 6.51x, C `40.55 ms` by 6.55x, Go `56.41 ms`, Node `116.53 ms`, Python/NumPy `793.96 ms`).
  - **Subspace (#1 overall):** Alien `3.31 ms` (beats C `4.48 ms` by 1.35x, Rust `5.31 ms` by 1.60x, Go `7.97 ms`, Node `30.31 ms`, Python/NumPy `241.95 ms`).
- **Optimizations landed (`lib/sysid_dmd.aln`):** Interleaved square W+V single-buffer Jacobi (`lean-sq-flat` + `jacobi-sq` + `rot-pair-wv!`, halving rotation loops, calls, and BCE preheaders), 8-way 4-accumulator `self-dot8` + 4-accumulator `ext-dot4`, sqrt-free squared-norm threshold testing, and 1-division small-angle shear (`|aqq - app| > 3e8 |apq|`, within `<= 1 ULP` of the standard rotation) flipped Exact DMD ahead of GCC 15.2.1 `-O3 -march=native` while keeping full 64-column Householder QR + one-sided Jacobi parity. Auto-vectorizing paired column Givens rotations with 256-bit AVX2+FMA3 would widen the lead further.
