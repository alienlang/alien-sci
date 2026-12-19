# SPICE benchmark

From the repository root, with the native tools built and `alien-run` on `PATH`:

```sh
ALIEN_BENCH_CPU=0 ALIEN_BENCH_ROUNDS=6 ./bench/spice/run.aln --out-json bench/spice/results.json
```

Choose a quiet CPU in your process's allowed mask. The runner logs `uptime`, pins each child to that CPU, sets numerical and Go thread limits to one, discards one warm-up round, and rotates the arm order for subsequent rounds. The reported medians are process wall times, including startup, fixture assembly, solving, and checksum. They exclude compiler time and the separate C sanitizer run. Use `ALIEN_CC`, `ALIEN_GCC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, `ALIEN_SANITIZER_CC`, or `ALIEN_OUT_JSON` to select specific installed tools and JSON output. Point Node and Python at their actual interpreters if the default executable is a site wrapper. Checked-in pinned measurements live in [`results.json`](results.json).

- **`mesh`:** Twenty independent DC solves of a 15 by 15 1 kΩ resistor mesh, with 0 V and 1 V Dirichlet columns. Fold all 225 node voltages from every solve.
- **`bridge`:** 400 trapezoidal steps of a four-diode Shockley bridge driven by a 3 V, 100 Hz sine. A parallel 1 kΩ and 10 µF load filters the differential output; two 10 MΩ reference resistors anchor the otherwise weakly determined common-mode voltage during cutoff. Fold each differential output.
- **`ladder`:** 1,000 frequencies from 100 Hz to 100 kHz on a 12-node ladder of series inductors and shunt capacitors and resistors. Fold the real and imaginary load voltage at each frequency.

Every arm folds voltages rounded to 100 nV into a fixed 31-bit checksum. A mismatch stops the run. C, Rust, Go and Node independently assemble and eliminate row-major MNA equations. NumPy uses LAPACK, including a native complex matrix for AC. Alien also computes verification residuals and AC magnitude/phase, and uses its general netlist parser, safeguarded Newton solver and typed output records. The reference fixtures are statically generated in their host languages; their wall times are not raw LU-only comparisons. No reference compiler or NumPy code is used by the simulator itself.

## Latest Verified Results (`results.json`, 3/3 `#1` Clean Sweep)

- **Pinned CPU 50 medians (7 rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan clean, all 18 arms `med/min <= 1.149`, max Alien `1.118`, `1.42x` equal-suite geomean vs best native):** Alien sweeps **3/3 (`100%`) `#1` overall** on process wall time with exact quantized parity across all 6 languages:
  - **`mesh` (`#1` overall):** Alien **`6.65 ms`** (**1.50x** vs C `9.97 ms`, **1.69x** Rust `11.22 ms`, **2.96x** Go `19.67 ms`, **15.83x** Node `105.23 ms`, **16.33x** Python `108.53 ms`).
  - **`bridge` (`#1` overall):** Alien **`5.53 ms`** (**1.01x** vs C `5.61 ms`, **1.12x** Rust `6.17 ms`, **1.29x** Go `7.12 ms`, **13.50x** Node `74.65 ms`, **19.79x** Python `109.42 ms`).
  - **`ladder` (`#1` overall):** Alien **`5.52 ms`** (**1.88x** vs C `10.39 ms`, **2.25x** Rust `12.41 ms`, **3.40x** Go `18.76 ms`, **15.13x** Node `83.56 ms`, **20.35x** Python `112.40 ms`).
