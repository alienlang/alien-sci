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

## Verified Results & Active WIP (`results.json`, CPU 159, 5 Rounds, GCC 15.2.1, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps C `-O3` **3/3** and ranks outright **`#1` overall** on **2/3** workloads (`med/min <= 1.036`, exact quantized checksum parity):

- **Complex Zoeppritz (20,000 angle/interface pairs, `#1` overall):** Alien **`1.57 ms`** beats C `1.67 ms` (**1.06x**), Rust `2.00 ms` (**1.28x**), Go `2.04 ms` (**1.30x**), Node `5.55 ms` (**3.53x**), and Python/NumPy `135.97 ms` (**86.62x**).
- **Layered tau-p and Geiger LM (100 events x 12 picks, `#1` overall):** Alien **`1.55 ms`** beats Rust `2.16 ms` (**1.40x**), C `2.36 ms` (**1.52x**), Go `2.61 ms` (**1.69x**), Node `3.74 ms` (**2.42x**), and Python/NumPy `141.88 ms` (**91.71x**).
- **Six-layer Dunkin Rayleigh dispersion (200 frequencies, `Active WIP` vs Rust):** Alien **`7.94 ms`** beats C `10.01 ms` (**1.26x**), Go `11.96 ms` (**1.51x**), Node `13.61 ms` (**1.71x**), and Python/NumPy `327.17 ms` (**41.22x**), while trailing Rust `7.67 ms` by `3.4%` (`Active WIP`).
