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

## Open Compiler Optimization Opportunities (Active WIP)

- **10-stage lossy Redheffer cascade (`1.02 ms` vs Rust `1.68 ms`, C `1.74 ms`, Go `3.09 ms`, CPU 153, 5 rounds, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean)**: Alien ranks #1 across all six arms (1.64x faster than Rust, 1.70x faster than C).
- **Planar 16x16 array factor (`3.49 ms` vs C `4.06 ms`, Rust `4.12 ms`)**: Alien ranks #1 across all six arms (1.16x faster than C, 1.18x faster than Rust).
- **Four-port `S -> Z -> Y -> S` + renormalization (`2.93 ms` vs Rust `2.66 ms`, C `3.07 ms`, Go `6.33 ms`, Active WIP vs Rust)**: Alien beats C by 1.05x and trails Rust by 1.10x; remaining gap vs Rust is per-write `f64-vec-set` nursery/bounds checks inside the 4x4 Gauss-Jordan inversion plus `ieee/f64-floor` and `rt_b_f64_to_int` quantization in `checksum`, which are Active WIP.
