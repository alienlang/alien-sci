# Atmospheric kernel benchmark

Run `PATH="$PWD/build:$PATH" ./bench/atmo_met/run.aln` from the repository root. Set `ATMO_CPU` to an allowed logical CPU with low competing activity, and `ATMO_ROUNDS` to select the number of samples (default 5). The runner discovers GCC, Clang, Rust, Go, Node, and Python with NumPy. Use `ATMO_CC`, `ATMO_CLANG`, `ATMO_RUSTC`, `ATMO_GO`, `ATMO_NODE`, or `ATMO_PYTHON` to select an executable. `ATMO_RESULTS` overrides the destination; `TMPDIR` controls private scratch.

The three workloads use the same scalar binary64 formulas, inputs, solver iteration rules, and output checksums in all six languages:

- **Psychrometrics:** 25,000 temperature, pressure and humidity states. Each state contributes saturation pressure, wet bulb, LCL pressure and temperature, and Bolton equivalent potential temperature.
- **Sounding:** 2,000 surface-saturated soundings of 40 levels. Every parcel follows the two-column extrapolated RK4 liquid-water pseudoadiabat; signed buoyancy segments are split in log pressure to calculate CAPE, CIN, LFC, and EL.
- **Radiation:** 500 atmospheric columns, each with 60 layers in three shortwave bands. The solver scales and doubles a thin response, adds each column bottom-up, and recovers all up, down, beam, and layer-absorption lanes top-down.

Per-workload checksums round a weighted sum to 0.001. The weights and order are fixed in the source. The data are not vectorized across atmospheric columns; NumPy initializes binary64 buffers for the Python scalar traversal. The Alien arm calls the public validated library; the other arms are standalone implementations of the same numerical path for these fixtures. Every arm does a full warm-up and Node also makes 500 untimed kernel calls using native `Number`. Timings include checksum calculation but exclude process launch, compilation, and warm-up. The runner pins all samples to the same logical CPU, preserves each sample and host `uptime`, and runs the C arm with Clang C11 ASan, UBSan and LSan before writing [`results.json`](results.json).

For independent numerical validation (including Murphy–Koop Decimal references, SciPy DOP853 and matrix exponential oracles), run [`tests/run_pkg_test.aln`](../../tests/run_pkg_test.aln) with `atmo_met`. The benchmark checks checksum agreement, not the physical correctness of shared formulas.

## Verified Results (`results.json`, CPU 84, 7 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms have `med/min <= 1.017` (max Alien `1.009`), and Alien sweeps **3/3 (`100%`) `#1`** (`5.11x` equal-suite geomean vs best native):

- **`psychro` (`#1` overall):** Alien **32.89 ms** (**7.70x** vs C `253.28 ms`, **8.28x** vs Rust `272.37 ms`, **9.34x** vs Go `307.22 ms`, **13.73x** vs Node `451.69 ms`, **110.21x** vs Python/NumPy `3,624.69 ms`).
- **`sounding` (`#1` overall):** Alien **141.48 ms** (**5.84x** vs C `826.09 ms`, **6.15x** vs Rust `870.62 ms`, **7.67x** vs Go `1,085.35 ms`, **9.01x** vs Node `1,274.97 ms`, **80.59x** vs Python/NumPy `11,400.80 ms`).
- **`radiation` (`#1` overall):** Alien **4.21 ms** (**2.96x** vs C `12.49 ms`, **3.13x** vs Rust `13.18 ms`, **3.80x** vs Go `16.01 ms`, **8.69x** vs Node `36.62 ms`, **126.35x** vs Python/NumPy `532.48 ms`).
