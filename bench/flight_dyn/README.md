# Fixed-wing atmosphere and airdata benchmark

Run `./bench/flight_dyn/run.aln` from the repository root after `make compiler tools`. The harness needs GCC, Clang with AddressSanitizer/UndefinedBehaviorSanitizer/LeakSanitizer runtimes, Rust, Go, Node, Python with NumPy, `taskset`, `timeout`, and `uptime`. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN` can select executables. Set `ALIEN_FLIGHT_CPU` to an idle logical CPU; `ALIEN_FLIGHT_ROUNDS` defaults to five.

Each implementation evaluates the same 50,000 deterministic geometric-altitude/TAS pairs. The timed loop includes generation of physical inputs, hydrostatic layer evaluation (including the molecular correction), subsonic and supersonic pitot calibration, and hashing twelve quantized output lanes. All implementations use the same stable near-zero series and bounded supersonic bisection. Python uses NumPy to materialize the index fixture outside the measured interval, then exercises the same scalar math. Node runs the whole 50,000-condition sweep before timing. No startup or input file parsing is timed.

Every measured sample must match the independently sanitized C checksum. The harness rotates the language order between rounds, pins all arms to the same logical CPU, and saves raw samples, medians, tool versions, and before/after `uptime` in [results.json](results.json). These results cover the atmosphere/airdata table only. Aircraft trim/RK4 and Dubins paths have numerical oracles in the test suite, not six-language timing results.

## Latest Verified Results (`results.json`, CPU 38, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 6 arms `med/min <= 1.021` (max Alien `1.005`), exact 6-language checksum parity (`417737169`), `2.18x` equal-suite geomean vs best native (`1/1 #1`):

- **ISA 1976 + Rayleigh-Pitot TAS-to-CAS/EAS (50,000 conditions, `#1` overall):** Alien **6.65 ms** (**2.18x** vs C `14.52 ms`, **2.72x** Rust `18.09 ms`, **3.01x** Go `20.03 ms`, **3.59x** Node `23.89 ms`, **69.57x** Python/NumPy `462.62 ms`).
