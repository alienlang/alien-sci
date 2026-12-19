# Photovoltaic physics benchmark

Run `PATH="$PWD/build:$PATH" ./bench/pv_solar/run.aln` from the repository root. It builds the Alien, C, Rust, and Go arms and uses the actual Node and Python executables, not startup wrappers. For nonstandard tool locations, set `PV_CC`, `PV_CLANG`, `PV_RUSTC`, `PV_GO`, `PV_NODE`, or `PV_PYTHON`. Set `PV_CPU` to a quiet logical CPU allowed by your affinity mask, `PV_ROUNDS` to the number of timing samples (default 5), and `PV_RESULTS` to override `results.json`. NumPy is required for the Python arm. The benchmark tools are optional and not library dependencies.

All arms use binary64 arithmetic with scalar accumulation in fixture order. A workload performs:

- **Annual solar:** 8,760 hourly UTC points at each of six sites. Spencer declination and equation of time feed the east/north/up transform. Daylight points also compute Kasten-Young pressure-corrected air mass and Hay-Davies plane-of-array irradiance.
- **Diode sweep:** 20,000 operating conditions; five direct voltage inputs per condition plus a global single-diode MPP. The current solve uses Wright omega with a junction residual correction. MPP bisects the analytic first-order condition in the junction coordinate.
- **Shading and detailed balance:** 500 three-substring strings and 500 bandgaps. Each string models 60 cells as three equivalent 20-cell groups with fixed-drop bypass; the dim and bright regions are searched separately on their active intervals. The SQ arm brackets the radiative optimum using the generalized Planck photon tail and its derivative at 6,000 K and 300 K, with the solar view replacing the same solid angle of ambient thermal radiation. The reference kernels specialize to fixture bounds (e.g., finite shunt and positive series resistance); the Alien arm uses the public checked APIs. Library math primitives and reference intrinsics can round differently.

The runner pins every arm to the same CPU and interleaves language order. A full warmup precedes each timed sample; Node also runs at least 500 scalar kernel calls first. Go uses native `float64` values with no large by-value arrays. Node and Python reuse binary64 scratch; Node timing and checksums do not use `BigInt`. The timer excludes process startup, compilation, and warmup. Each workload's fixed-order sum is rounded after scaling by 1,000. All measured arms and the Clang C11 ASan/UBSan/LSan reference must match the pinned integer checksums before [`results.json`](results.json) is written.

## Latest Verified Results (`results.json`, CPU 97, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **3/3 (`100%`) `#1` overall** across all six languages (all 18 arms `med/min <= 1.018`, exact integer checksum parity, `3.32x` equal-suite geomean vs best native):

- **Annual solar (`solar`, `#1` overall):** Alien **6.00 ms** (**1.58x** faster than Rust `9.46 ms`, **1.64x** C `9.81 ms`, **1.93x** Node `11.57 ms`, **2.07x** Go `12.38 ms`, **14.41x** Python/NumPy `86.38 ms`).
- **Diode sweep (`diode`, `#1` overall):** Alien **17.24 ms** (**3.74x** faster than Rust `64.40 ms`, **4.08x** C `70.40 ms`, **5.79x** Go `99.74 ms`, **5.80x** Node `99.91 ms`, **81.30x** Python/NumPy `1,401.27 ms`).
- **Shading and detailed balance (`shade-sq`, `#1` overall):** Alien **2.99 ms** (**6.21x** faster than Rust `18.58 ms`, **6.81x** C `20.37 ms`, **10.19x** Node `30.49 ms`, **11.30x** Go `33.81 ms`, **81.90x** Python/NumPy `245.06 ms`).
