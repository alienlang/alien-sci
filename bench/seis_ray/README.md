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

## Verified Results (`results.json`, CPU 7, 5 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **`3/3 = 100% #1` overall** across all 6 languages (all-arm worst `med/min <= 1.020`, exact quantized checksum parity):

- **Six-layer Dunkin Rayleigh dispersion (200 frequencies, `#1` overall):** Alien **`6.14 ms`** beats Rust `7.76 ms` (**1.26x**), C `10.16 ms` (**1.65x**), Go `12.21 ms` (**1.99x**), Node `13.74 ms` (**2.24x**), and Python/NumPy `338.64 ms` (**55.11x**).
- **Layered tau-p and Geiger LM (100 events x 12 picks, `#1` overall):** Alien **`1.59 ms`** beats Rust `2.18 ms` (**1.37x**), C `2.37 ms` (**1.50x**), Go `2.58 ms` (**1.63x**), Node `3.79 ms` (**2.39x**), and Python/NumPy `142.95 ms` (**90.19x**).
- **Complex Zoeppritz (20,000 angle/interface pairs, `#1` overall):** Alien **`1.56 ms`** beats C `1.69 ms` (**1.08x**), Rust `2.00 ms` (**1.28x**), Go `2.08 ms` (**1.33x**), Node `5.64 ms` (**3.60x**), and Python/NumPy `139.11 ms` (**88.94x**).
