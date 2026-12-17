# Acoustics benchmark

`./bench/acoust_room/run.aln` from the repository root builds the six arms, runs the independent Clang C11 ASan/UBSan/LSan gate, and records medians and raw samples in [`results.json`](results.json). Add `build/` to `PATH` for `alien-run`. The runner accepts `ALIEN_ACOUST_CPU`, `ALIEN_ACOUST_ROUNDS`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, and the standard Alien compiler, Node, Go, Rust, and Python overrides. The Python interpreter must have NumPy installed. It uses one pinned CPU per arm, one BLAS thread, and excludes builds, process startup, checksumming, and output from elapsed time. Fixture construction is included.

## Fixtures

- **RIR:** 2,625 integer image paths within total reflection order 12, per-wall pressure coefficients, 48 kHz, 16,384 output samples, and a 16-tap centered Hann sinc. Order 12 counts the Manhattan ball, not the enclosing cube or all candidate mirrors.
- **Duct:** Seven lossless cylinders and one closed-end side stub, cascaded as homogeneous ABCD matrices at 4,000 frequencies from 50 Hz in 0.75 Hz steps. The output is transmission loss referenced to matched real ports.
- **Array:** Fifty 1,024-sample, eight-channel frames. Each frame compares all seven observed channels against the reference using circular GCC-PHAT, fourfold Hermitian spectral padding, and a local parabolic fit. Two independently generated eight-microphone snapshot pairs at 950 and 1,700 Hz exercise rank-two MUSIC on 41 look directions each. Snapshots are supplied in frequency space so the rank is known, separately from the broadband delay fixture. Modified Gram-Schmidt produces the same two-source signal subspace as eigendecomposition of the rank-two snapshot covariance.

The arms solve the same numerical problems with binary64 and native integer operations. The FFT implementations use native radix transforms (including NumPy's PocketFFT); vectorization and library implementations are not forced to match across languages. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, Go uses `GOAMD64=v3`, and Alien uses `-O2 --strict-types`. Node uses 512 warmup calls per workload (512 complete array frames and eight full array batches for the array workload). Only the final run in each process is timed.

Every output lane must be finite. The harness compares the exact 32-bit word checksum of all lanes after rounding `10^7*x/(1+abs(x))` to nearest, ties away from zero. This catches changes in grid values, delays, or lane order without claiming bit-identical floating-point results across six language runtimes. The separate Alien oracle suite checks raw IEEE SHA-256 parity across optimization levels, heap sizes, and AArch64.

## Verified Results (`results.json`, CPU 140, 7 rounds, GCC 15.2.1, 3/3 `#1`)

- **`rir` (`#1`):** Alien **0.277 ms** (`2.43x` faster than Rust `0.674 ms`, `2.54x` C `0.702 ms`, `3.20x` Go `0.885 ms`, `2.57x` Node `0.712 ms`, `17.3x` NumPy `4.793 ms`).
- **`duct` (narrow `#1` / near-tie with Rust):** Alien **0.799 ms** (`1.01x` faster than Rust `0.804 ms` [0.6% margin], `1.26x` C `1.009 ms`, `1.39x` Go `1.113 ms`, `1.49x` Node `1.195 ms`, `1.73x` NumPy `1.380 ms`).
- **`array` (`#1`):** Alien **26.66 ms** (`1.54x` faster than C `40.99 ms`, `1.70x` Rust `45.22 ms`, `1.83x` Go `48.67 ms`, `2.54x` Node `67.63 ms`, `1.58x` NumPy `42.13 ms`).
