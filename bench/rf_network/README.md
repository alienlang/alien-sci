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

- **Planar 16x16 array factor (`3.38 ms` vs C `4.00 ms`, Rust `4.62 ms`)**: Alien ranks #1 across all six arms.
- **10-stage lossy Redheffer cascade (`1.70 ms` vs Rust `1.52 ms`, C `1.74 ms`)**: `rf-cascade-repeat` (3x-unrolled sequential Redheffer star products in registers) reduced cascade latency from `1.96 ms` to `1.70 ms`, beating GCC 15.2.1 C (`1.74 ms`); remaining ~0.18 ms vs Rust is per-bin `rf-line-s` cross-module float boxing and separate `cos`/`sin` calls, which is Active WIP.
- **Four-port S-Z-Y-S + renormalization (`4.69 ms` vs C `3.03 ms`, Rust `3.10 ms`)**: Zero-boxing 6-GPR `inv4-step!`, packed `cd` renormalization, and fused `finish4-renorm!` reduced heap allocation by 1.8x and latency from `5.04 ms` to `4.69 ms`. Remaining gap vs C/Rust is per-write `f64-vec-set` nursery/bounds checks across 128 writes per 4x4 inversion plus `rt_b_f64_to_int` quantization in `checksum`; coalesced constant-index store checks and unboxed `cvttsd2si` are Active WIP.
