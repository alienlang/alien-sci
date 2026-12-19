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

## Verified Results (`results.json`, CPU 77, 7 Interleaved Rounds, 3/3 `#1`)

Pinned logical CPU `77`, 7 interleaved rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=fast`, Clang 21.1.0 C ASan+UBSan+LSan clean, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 (all compiled and Python arms `med/min <= 1.021`, max Alien `1.020`; Node `packed` `1.242`, disclosed):

- **`mesh` (`#1` overall):** Alien **`14.37 ms`** vs Rust `72.74 ms` (**5.06x**), C `83.54 ms` (**5.81x**), Node `157.14 ms` (**10.93x**), Go `169.28 ms` (**11.78x**), Python/NumPy `2,706.89 ms` (**188.31x**).
- **`pbr` (`#1` overall):** Alien **`2.88 ms`** vs C `4.81 ms` (**1.67x**), Rust `4.92 ms` (**1.71x**), Node `8.37 ms` (**2.91x**), Go `11.35 ms` (**3.95x**), Python/NumPy `74.61 ms` (**25.94x**).
- **`packed` (`#1` overall):** Alien **`1.90 ms`** vs C `2.06 ms` (**1.09x**), Rust `2.60 ms` (**1.37x**), Go `4.38 ms` (**2.30x**), Node `11.99 ms` (**6.31x**), Python/NumPy `81.64 ms` (**42.97x**).

