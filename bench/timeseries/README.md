# Time-series benchmark

Run the five-arm comparison from a built checkout:

```sh
PATH="$PWD/build:$PATH" ./bench/timeseries/run.aln --cpu 0 --rounds 3
```

Choose one available, lightly loaded logical CPU and check its SMT sibling too. `ALIEN_PYTHON_BIN` can select a real Python executable if `/usr/bin/python3` is not the desired interpreter. The runner pins every arm to one CPU, rotates the starting language each round, and reports wall-clock kernel nanoseconds (median, minimum and maximum) alongside before/after `uptime`. It excludes process startup, compilation, input generation and checksum calculation. Go builds offline. The C timed arm uses `-O3 -march=native`; a separate untimed binary must pass ASan, UBSan and LSan on all four workloads.

- **Kalman + RTS:**
  - **Input and measured outputs:** 20,000 steps, 6 state and 3 observation lanes, coupled measurement noise. Log likelihood and every predicted, filtered and smoothed mean and covariance.
  - **Pinned checksum:** 771181207
- **PELT:**
  - **Input and measured outputs:** 20,000 points with 10 planted mean shifts. Exact pruned SSE partition, penalty 16, all cut indices and optimum cost.
  - **Pinned checksum:** 1034042990
- **STL + Holt-Winters:**
  - **Input and measured outputs:** 20,000 points, period 24. Phase and trend spans 7 and 35, one LOESS pass (no robust outer iterations). All decomposition components, 48 additive forecasts and intervals, and RMS innovation scale.
  - **Pinned checksum:** 1219249382
- **Rolling + ACF:**
  - **Input and measured outputs:** 100,000 points, trailing width 63, sample standard deviation (`ddof=1`), biased ACF at lags 0 through 64. All output lanes.
  - **Pinned checksum:** 1987801956

Each arm implements the algorithms in its own language. Inputs are deterministic dyadic sequences. To check exact agreement without depending on floating-point contraction or `log` implementations, each output lane is rounded to the nearest `1e-5` (ties away from zero), then mixed into an integer checksum modulo `2,147,483,647`. The runner checks every timed and sanitizer sample against the fixed expected values. This is not a claim of raw-bit cross-language floating-point parity. The [test suites](../../tests/timeseries_test.aln) separately check the full-precision numerical oracles.
