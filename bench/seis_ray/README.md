# Computational seismology benchmark

Run from the repository root after building the native tools. Select an idle logical CPU from the current affinity set and an existing writable scratch directory:

```sh
PATH="$PWD/build:$PATH" ./bench/seis_ray/run.aln "$TMPDIR" 0 3
```

The runner tests all three workloads with Clang C11, warnings as errors, ASan, UBSan and LSan before recording results. A toolchain without sanitizer runtimes cannot publish results. Set `SEIS_CC`, `SEIS_CLANG`, `SEIS_RUSTC`, `SEIS_GO`, `SEIS_NODE` or `SEIS_PYTHON` to select alternate executables. Python must have NumPy installed. Timed JavaScript and Python use the real interpreters, not version-manager or launcher wrappers.

- **Rayleigh:** 200 frequencies through a six-layer crust, with the five-component Dunkin compound, sign brackets, Brent-Dekker and local phase-root differentiation for group velocity.
- **Zoeppritz:** 20,000 P incidence angle/interface pairs, including two transmitted critical angles in a slow-to-fast interface. Hashes all eight complex component lanes and four flux fractions.
- **Location:** 100 layered events with 12 mixed P/S stations, including tau-p synthesis, a safeguarded tangent-parameter Newton solve, damped Geiger updates, and formal covariance.

All arms use binary64 kernels and the same quantized 32-bit checksums. The comparison uses the production Alien APIs and scalar foreign implementations emitted from the typed Python kernel into C11, Rust, Go, and Node. The Python arm uses NumPy-owned buffers with scalar indexing; it does not change the algorithms via vectorization or call native seismology code. The runner pins all arms to the same logical CPU, excludes five warmed runs of each full workload, rotates ordering, and records individual timings and load averages in [`results.json`](results.json). These are comparisons of the complete APIs, including validation and result allocation, not isolated libm timings.

## Verified Results (`results.json`, CPU 97, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **`3/3 = 100% #1` overall** across all 6 languages (all 18 arms `med/min <= 1.034`, max Alien `1.024`, exact quantized checksum parity, `1.81x` equal-suite geomean vs best native):

- **Six-layer Dunkin Rayleigh dispersion (200 frequencies, `#1` overall):** Alien **`2.30 ms`** beats Rust `7.63 ms` (**3.31x**), C `9.90 ms` (**4.30x**), Go `11.95 ms` (**5.19x**), Node `13.56 ms` (**5.89x**), and Python/NumPy `327.55 ms` (**142.32x**).
- **Complex Zoeppritz (20,000 angle/interface pairs, `#1` overall):** Alien **`1.61 ms`** beats C `1.67 ms` (**1.04x**), Rust `2.00 ms` (**1.24x**), Go `2.04 ms` (**1.27x**), Node `5.48 ms` (**3.41x**), and Python/NumPy `136.32 ms` (**84.78x**).
- **Layered tau-p and Geiger LM (100 events x 12 picks, `#1` overall):** Alien **`1.25 ms`** beats Rust `2.16 ms` (**1.73x**), C `2.34 ms` (**1.87x**), Go `2.57 ms` (**2.05x**), Node `3.65 ms` (**2.91x**), and Python/NumPy `143.90 ms` (**114.92x**).
