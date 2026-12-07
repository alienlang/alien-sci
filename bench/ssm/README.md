# Linear-Gaussian state-space benchmarks

`./bench/ssm/run.aln` builds and compares the Alien, C, Rust, Go, Node/V8, and Python/NumPy arms on Linux. It requires a built Alien toolchain, `taskset`, `uptime`, C and Rust compilers, Go, Node, and Python with NumPy. The C sanitizer compiler must support ASan, UBSan, and leak detection. Override tool discovery with `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`. Point Node and Python directly at the interpreters, not telemetry wrappers. Use `ALIEN_BENCH_CPU` to select an idle CPU in your affinity mask and `ALIEN_BENCH_ROUNDS` to set the number of interleaved rounds.

All arms use the same binary-exact dense model coefficients and observations, double precision, full contiguous row-major outputs, and the same Gaussian algorithms:

- `filter`: 10,000 frames, 8 states, 4 channels; diagonally equilibrated innovation Cholesky, Joseph covariance update, full prediction-error likelihood and filter tape.
- `smooth`: same model and frames; filter, then De Jong-Koopman backward information recursion and lag-one covariance output, without inverting state covariances.
- `em`: 2,000 frames, 6 states, 4 channels, 25 iterations; Shumway-Stoffer updates of full `Q` and `R` from framewise centered residual moments, with `F`, `H`, `a0`, and `P0` fixed. Includes the initial and all 25 subsequent E-steps and their likelihoods.

The timer covers one complete workload and checksum after an untimed in-process warmup, excluding input creation, compilation, and process or interpreter startup. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, Go uses `GOAMD64=v3`, and the runner limits numerical threading to one core. C, Rust, Go, and Node implement the same scalar kernels; NumPy uses dense array operations for the same matrix products, Cholesky and triangular solves. Six-decimal quantized aggregate checksums combine the likelihood and two order-dependent reductions of every emitted array. The separate C sanitizer run must match those checksums before the runner writes [results.json](results.json).

The pure test suite carries the joint-normal and diffuse oracles. To independently regenerate its local-level and local-linear-trend references, run `OPENBLAS_NUM_THREADS=1 python3 bench/ssm/oracle.py` with NumPy, SciPy, and statsmodels installed. This is an optional reference tool, not a dependency of Alien's modules or tests.
