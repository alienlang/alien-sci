# Linear-Gaussian state-space benchmarks

`./bench/ssm/run.aln` builds and compares the Alien, C, Rust, Go, Node/V8, and Python/NumPy arms on Linux. It requires a built Alien toolchain, `taskset`, `uptime`, C and Rust compilers, Go, Node, and Python with NumPy. The C sanitizer compiler must support ASan, UBSan, and leak detection. Override tool discovery with `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`. Point Node and Python directly at the interpreters, not telemetry wrappers. Use `ALIEN_BENCH_CPU` to select an idle CPU in your affinity mask and `ALIEN_BENCH_ROUNDS` to set the number of interleaved rounds.

All arms use the same binary-exact dense model coefficients and observations, double precision, full contiguous row-major outputs, and the same Gaussian algorithms:

- `filter`: 10,000 frames, 8 states, 4 channels; diagonally equilibrated innovation Cholesky, Joseph covariance update, full prediction-error likelihood and filter tape.
- `smooth`: same model and frames; filter, then De Jong-Koopman backward information recursion and lag-one covariance output, without inverting state covariances.
- `em`: 2,000 frames, 6 states, 4 channels, 25 iterations; Shumway-Stoffer updates of full `Q` and `R` from framewise centered residual moments, with `F`, `H`, `a0`, and `P0` fixed. Includes the initial and all 25 subsequent E-steps and their likelihoods.

The timer covers one complete workload and checksum after an untimed in-process warmup, excluding input creation, compilation, and process or interpreter startup. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, Go uses `GOAMD64=v3`, and the runner limits numerical threading to one core. C, Rust, Go, and Node implement the same scalar kernels; NumPy uses dense array operations for the same matrix products, Cholesky and triangular solves. Six-decimal quantized aggregate checksums combine the likelihood and two order-dependent reductions of every emitted array. The separate C sanitizer run must match those checksums before the runner writes [results.json](results.json).

The pure test suite carries the joint-normal and diffuse oracles. To independently regenerate its local-level and local-linear-trend references, run `OPENBLAS_NUM_THREADS=1 python3 bench/ssm/oracle.py` with NumPy, SciPy, and statsmodels installed. This is an optional reference tool, not a dependency of Alien's modules or tests.

## Verified Results (`results.json`, CPU 77, 7 Interleaved Rounds, 3/3 `#1`)

Pinned logical CPU `77`, 7 interleaved rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=fast`, Clang 21.1.0 C ASan+UBSan+LSan clean, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 (all 18 arms `med/min <= 1.079`, max Alien `1.034`):

- **`filter` (`#1` overall):** Alien **`25.47 ms`** vs C `44.97 ms` (**1.77x**), Rust `55.27 ms` (**2.17x**), Go `86.70 ms` (**3.40x**), Node `227.82 ms` (**8.95x**), Python/NumPy `1,641.71 ms` (**64.47x**).
- **`smooth` (`#1` overall):** Alien **`47.16 ms`** vs C `74.08 ms` (**1.57x**), Rust `92.60 ms` (**1.96x**), Go `143.66 ms` (**3.05x**), Node `389.91 ms` (**8.27x**), Python/NumPy `1,825.23 ms` (**38.70x**).
- **`em` (`#1` overall):** Alien **`126.51 ms`** vs C `259.56 ms` (**2.05x**), Rust `279.67 ms` (**2.21x**), Go `537.43 ms` (**4.25x**), Node `2,022.00 ms` (**15.98x**), Python/NumPy `10,274.12 ms` (**81.21x**).
