# Hydrology kernel benchmark

From the repository root, put `build` on `PATH` and run `./bench/hydro_pipe/run.aln`. The runner requires all six arms and an ASan/UBSan/LSan-enabled Clang before it writes the results. `HYDRO_CPU` selects a logical CPU and `HYDRO_ROUNDS` sets the sample count. Select alternate executables with `HYDRO_CC`, `HYDRO_CLANG`, `HYDRO_RUSTC`, `HYDRO_GO`, `HYDRO_NODE`, and `HYDRO_PYTHON`. The Python interpreter must have NumPy. `HYDRO_RESULTS` overrides the output path.

## Workloads

- **Pipe**: 64 nodes, 112 Hazen-Williams pipes, two fixed heads, and 50 diurnal demand states. Each state starts from the same head and flow guesses. All arms stamp the dense GGA Schur complement, eliminate it in the same order, audit node/pipe residuals, and backtrack if necessary.
- **Well**: 5,000 observations from three leaky-aquifer pumping histories. The kernels factor out the constrained log-space peak, split at the same exponent-drop bounds, and use the same adaptive GL8 rule and compensated accumulation.
- **Richards**: 100 cells and 500 implicit steps with a no-flow lower face and an imposed pressure at the top. All arms use the same van Genuchten-Mualem law, arithmetic face conductivity, modified Picard update, Thomas sweep, and water balance checks.

## Method

Times are medians on one pinned CPU with rotating arm order. Raw timings, compiler versions, workload checksums, and observed system load are in [results.json](results.json). Each arm times in process after warmup; startup and compilation are excluded, checksumming is included. Node warms up with at least 500 solver calls per workload and uses `Number`, not `BigInt`. Python uses float64 NumPy work arrays and vectorizes the dense row update, without substituting a different factorization. System math functions in the baselines and Alien's pure math functions can round differently, so every output head, flow, drawdown, and pressure lane is quantized at `1e-6` and mixed into an exact integer checksum. A mismatch or failed sanitizer invalidates the run.
