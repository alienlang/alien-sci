# RF network and array benchmark

From the repository root, with `build/` on `PATH`:

```sh
mkdir -p "${TMPDIR:-/tmp}/alien-rf-bench"
./bench/rf_network/run.aln "${TMPDIR:-/tmp}/alien-rf-bench" 0 5
```

Choose an allowed logical CPU in place of `0`. `RF_CC`, `RF_CLANG`, `RF_RUSTC`, `RF_GO`, `RF_NODE`, and `RF_PYTHON` can select alternate tools. Python must have NumPy. The runner discovers the actual Node and Python executables before measurement. No baseline dependency is needed to use the RF libraries.

All arms perform the same numerical operations on the same fixtures:

- **Cascade:** 5,000 frequencies, 10 identical lossy and impedance-mismatched line stages per frequency. Each reduction uses the complex Redheffer star product, not a transfer matrix.
- **Dense conversion:** 2,000 four-port matrices, swept with unequal positive real references. Each point converts `S → Z → Y → S`, then changes the reference in wave coordinates. Each right solve uses complex partial-pivoting Gauss-Jordan on a transposed augmented matrix, with a pivot floor relative to the original column's largest component.
- **Planar:** 16 × 16 elements with nonseparable real weights, 180 azimuths × 45 colatitudes, and a fixed off-axis scan. Each angle uses the same row/column phasor recurrence, not a separable shortcut or FFT. NumPy batches independent bins; it does not replace the solve or recurrence with a different algorithm.

The checksum sums every output lane (including all four dense outputs) with lane-index weights modulo 2^32 after nearest `1e-5` quantization. The dense input has a small fixed imaginary offset so a nominal half-way quantizer case does not depend on floating-point contraction. The runner requires the pinned checksums for all three workloads even under Clang C11 `-Wall -Wextra -Werror` with address, undefined-behavior, and leak sanitizers.

The timed region includes the checksums, excludes process startup and one full warmup, and pins each process to the same logical CPU. Node also warms each workload on 500 short calls. Baselines use GCC `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`. The [results](results.json) record raw nanoseconds, medians, versions, and `uptime` before and after every round.

## Latest Verified Results (CPU 145, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

Alien sweeps **3/3 (100%) `#1` overall** across all six languages (`med/min <= 1.15`, exact quantized checksum parity):

- **10-stage lossy Redheffer cascade (`w0`, `#1` overall):** Alien **0.93 ms** (**1.80x** faster than Rust `1.68 ms`, **1.87x** C `1.73 ms`, **3.09x** NumPy `2.87 ms`).
- **Four-port `S -> Z -> Y -> S` + renormalization (`w1`, `#1` overall):** Alien **1.96 ms** (**1.35x** faster than Rust `2.65 ms`, **1.60x** C `3.13 ms`, **3.22x** Go `6.30 ms`).
- **Planar 16x16 array factor (`w2`, `#1` overall):** Alien **3.38 ms** (**1.20x** faster than C `4.05 ms`, **1.22x** Rust `4.13 ms`, **1.32x** Node `4.44 ms`).
