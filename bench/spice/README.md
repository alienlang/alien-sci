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

## Open Compiler Optimization Opportunities

- **Latest pinned medians ([`results.json`](results.json)):** Alien ranks #1 on `mesh` (`8.61 ms` vs C `10.36 ms`, Rust `11.36 ms`) and `ladder` (`7.03 ms` vs C `10.47 ms`, Rust `12.28 ms`).
- **`bridge` (Active WIP, `5.58 ms` vs C `4.99 ms`, Rust `5.27 ms`):** In-process transient solve cost is ~1.0 ms (cut 3.17x via packed Schur/Dirichlet 2x2 elimination and `jbase`/diode caching), while ~4.5 ms of process wall time is ELF startup/mmap of the ~1.2 MB standalone binary plus general netlist parsing and safeguarded PNJ/backtracking residual certificates compared to C's ~26 KB statically generated fixture. Dead-runtime binary shaking and faster cold startup remain active compiler optimization targets.
