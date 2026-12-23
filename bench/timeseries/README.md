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

Each arm implements the algorithms in its own language. Inputs are deterministic dyadic sequences. To check exact agreement without depending on floating-point contraction or `log` implementations, each output lane is rounded to the nearest `1e-5` (ties away from zero), then mixed into an integer checksum modulo `2,147,483,647`. The runner checks every timed and sanitizer sample against the fixed expected values. This is not a claim of raw-bit cross-language floating-point parity. The [test suites](../../tests/stdlib/stats/timeseries_test.aln) separately check the full-precision numerical oracles.

## Latest Verified Results (`results.json`, CPU 50, 7 Rounds, GCC 15.2.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All compiled and Python arms `med/min <= 1.081` (max Alien `1.081`; Node `rolling` `1.157` disclosed), exact 5-language checksum parity (`771181207`, `1034042990`, `1219249382`, `1987801956`), `4.10x` equal-suite geomean vs best native (`4/4 #1` clean sweep):

- **Kalman + RTS (`kalman`, `#1` overall):** Alien **10.22 ms** (**3.29x** vs C `33.62 ms`, **9.87x** Go `100.88 ms`, **59.26x** Node `605.65 ms`, **423.59x** Python `4,329.31 ms`).
- **PELT (`pelt`, `#1` overall):** Alien **17.51 ms** (**5.11x** vs C `89.53 ms`, **7.24x** Go `126.80 ms`, **7.71x** Node `135.06 ms`, **260.32x** Python `4,557.29 ms`).
- **STL + Holt-Winters (`seasonal`, `#1` overall):** Alien **0.791 ms** (**3.92x** vs C `3.102 ms`, **6.46x** Go `5.108 ms`, **29.43x** Node `23.29 ms`, **344.40x** Python `272.55 ms`).
- **Rolling + ACF (`rolling`, `#1` overall):** Alien **2.196 ms** (**4.29x** vs C `9.421 ms`, **4.66x** Go `10.24 ms`, **13.34x** Node `29.28 ms`, **234.50x** Python `514.88 ms`).
