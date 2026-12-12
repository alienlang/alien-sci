# Pure process-engineering benchmark

The three workloads call the public Alien solvers. The native and scripting reference arms independently run the same numerical algorithms and observables, with input validity established by the fixed fixture instead of the generalized library checks.

- **MESH:** 100 heat-coupled columns, each with 20 stages and five components. Use ideal Antoine `K`, safeguarded bubble-point Newton, Wang-Henke heat-balance flow updates, per-component Thomas elimination, and normalized stage compositions. Hash all stage mole fractions, temperatures, phase flows, and endpoint duties.
- **PBR:** 100 reactors, 500 classical RK4 steps each. Couple first- and second-order Arrhenius conversion, sensible heat and pressure-squared Ergun dynamics. Hash all three outlet observables.
- **Packed:** 50,000 points. Evaluate the two-term Ergun drop, the Wen-Yu minimum fluidization Reynolds number, and Kremser stage recovery at each point. Hash all three observables.

Each observable is scaled as specified in the arms, rounded to units of `1e-5`, and folded into a modular integer checksum. The JS accumulator stays exactly representable by a native `Number`. Python uses NumPy for packed binary64 fixtures and the same scalar loops as the other arms rather than substituting vectorized solvers. The timed section excludes setup and process startup, with 500 actual case-kernel warmup calls in Node. Runs are pinned to one logical CPU, with language order rotated between rounds. See [results.json](results.json) for raw runs, medians, checksums, runtime versions and the recorded load window.

From the repository root, build `compiler tools` and put `build/` on `PATH`, then run:

```sh
PATH="$PWD/build:$PATH" PROC_CPU=0 PROC_ROUNDS=5 ./bench/proc_eng/run.aln
```

Choose a CPU in the current affinity mask. `PROC_CC`, `PROC_CLANG`, `PROC_RUSTC`, `PROC_GO`, `PROC_NODE`, and `PROC_PYTHON` override the tool paths. `PROC_SCRATCH` takes an existing private scratch directory; otherwise the runner uses a temporary directory. `PROC_RESULTS` overrides the output file. The runner writes results only after all six checksums match and the warning-clean Clang C11 ASan, UBSan and LSan passes complete.

## Open Compiler Optimization Opportunities

On the current compiler (`build/alien -O2`), MESH distillation (`~59.52 ms` vs Rust `74.98 ms` / C `84.20 ms`) and packed-bed correlations (`~1.94 ms` vs C `2.03 ms` / Rust `2.87 ms`) both rank `#1` across all six arms, while non-isothermal PBR RK4 (`~4.85 ms` vs C `4.83 ms` / Rust `5.35 ms`) sits within `0.4%` (`19 us`) of GCC 15.2.1 `-O3 -march=native`:

- **Hardware FMA contraction (`vfmadd231sd`) on scalar polynomials and RK4 accumulations:** GCC 15.2.1 contracts `f64*` + `f64+` chains inside the Arrhenius polynomial evaluation and four RK4 substep updates into single-instruction FMAs, whereas Alien's x86-64 scalar backend emits separate `mulsd`/`addsd` instructions.

