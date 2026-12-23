# Epi/Pop benchmark

The runner checks the same three quantized aggregates in six single-CPU arms. The Alien arm calls the public libraries with strict types. Each other arm runs native code for its language, with binary64 arithmetic and no FFI into another benchmark arm. The Python arm uses NumPy to prepare zeroed buffers and uses scalar Python floats for recurrence loops. Node reuses `Float64Array` workspaces and warms each kernel 500 times before measuring.

- **Compartmental:** 500 scenarios with 16 groups. Solve for the dominant eigenpair by shifted power iteration, find the seeded final susceptible fractions by monotone cumulative-hazard iteration, and advance a two-census SEIRS trajectory with adaptive Dormand-Prince 5(4) to time 24.
- **Leslie:** 5,000 populations with 32 age classes. Bisect the logarithmic Euler-Lotka root, recover both eigenvectors and compute the dense sensitivity and elasticity, then project 100 censuses using the sparse Leslie recurrence.
- **Renewal:** 1,000 series of 365 observations. Each series yields 15 full 350-day posterior windows. Evaluate Gamma quantiles by bracketed bisection with an incomplete-Gamma series or continued fraction. Also solve 20,000 negative-binomial extinction roots by survival-fraction bisection. The long window fixture keeps the scalar Python run bounded; it is not an epidemiological recommendation.

The algorithms, tolerances and fixtures are matched. The library handles additional edge cases, and the arms use their own libm, allocation and fused-arithmetic behavior. The scalars contributed by each workload are summed and rounded to units of `1e-6`. These checksums guard the benchmark; [the oracle suite](../../tests/stdlib/stats/epi_pop_test.aln) checks numerical accuracy independently.

From the repository root with `build/alien` and `build/alien-run` available, choose a logical CPU in your affinity mask (shown here as CPU 0):

```sh
export PATH="$PWD/build:$PATH"
./bench/epi_pop/run.aln "$(mktemp -d)" 0 3
```

Set `EPI_CC`, `EPI_CLANG`, `EPI_RUSTC`, `EPI_GO`, `EPI_NODE` or `EPI_PYTHON` to override tool discovery. The runner uses GCC `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, Go `GOAMD64=v3`, and Alien `-O2`. It requires the Clang address, undefined-behavior and leak sanitizer runtimes for the separate C11 verification build. It rotates the starting language, records host load before and after, and only writes [results.json](results.json) after all checks pass. Startup and warmup are excluded. Raw samples and medians are integer nanoseconds.

## Latest Verified Results (`results.json`, CPU 16, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.011` (max Alien `1.004`), exact 6-language checksum parity (`2279643806`, `64634850534`, `6011611634`), `2.30x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **Compartmental (`compartment`, `#1` overall):** Alien **59.06 ms** (**1.29x** vs Rust `76.03 ms`, **1.29x** C `76.12 ms`, **1.81x** Go `106.92 ms`, **1.87x** Node `110.49 ms`, **91.24x** Python/NumPy `5,388.51 ms`).
- **Leslie (`leslie`, `#1` overall):** Alien **70.23 ms** (**2.60x** vs Rust `182.63 ms`, **2.67x** C `187.28 ms`, **3.48x** Go `244.49 ms`, **3.75x** Node `263.27 ms`, **94.32x** Python/NumPy `6,623.98 ms`).
- **Renewal (`renewal`, `#1` overall):** Alien **219.64 ms** (**3.62x** vs C `794.71 ms`, **3.77x** Rust `829.10 ms`, **4.15x** Go `912.57 ms`, **4.30x** Node `943.40 ms`, **151.17x** Python/NumPy `33,203.44 ms`).
