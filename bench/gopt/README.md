# Global optimization benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/gopt/run.aln <scratch-parent> <logical-cpu> 5
```

The scratch parent must exist. Use an idle logical CPU whose SMT sibling is also idle, and keep other benchmarks off that core. Optional executable overrides are `GOPT_CC`, `GOPT_SAN_CC`, `GOPT_RUSTC`, `GOPT_GO`, `GOPT_NODE`, and `ALIEN_PYTHON_BIN`. Python needs NumPy. Clang needs the ASan, UBSan and LSan runtimes. The runner retains all scratch builds for inspection; the only repository output is [`results.json`](results.json), written after every arm passes.

| Workload | Fixed work |
|---|---|
| Active CMA-ES | 20D rotated ellipsoid, condition number `1e6`, 600 generations of 12 samples plus the initial mean |
| SHADE | 15D Rastrigin and 15D Ackley, each with 60 Latin-hypercube points and 250 generations of 60 trials, without local polish |
| DIRECT | Hartmann-6, classic half-diagonal selection and `eps=1e-9`; the 15,000-call cap allows 14,999 calls because every split probes a pair |

The Alien arm calls the public package. The five reference arms share a typed scalar implementation in [`baseline.py`](baseline.py). [`gen_arms.py`](gen_arms.py) emits native C11, Rust, Go, and JavaScript to the run's scratch directory. The Python arm uses binary64 NumPy storage and scalar loops, not SciPy or a compiled optimizer. The implementations use the same selection rules, weights, objectives, seeds, budgets and initialization; native transcendental functions, contraction, and workspace layouts can differ. Node implements the same SplitMix64 stream with two 32-bit lanes and `Math.imul`, without per-draw `BigInt` allocation.

Exact cross-arm keys are checked on every sample. CMA-ES uses a relative convergence key, `floor(1e5 * final / initial) = 0`. This verifies a drop of over five decimal orders after the fixed budget, not identical trajectories. Rastrigin, Ackley and Hartmann-6 use signed nearest-integer keys after multiplying by `1e4`, `1e9` and `1e9`, respectively. Unquantized scores are retained so the different resolutions cannot be mistaken for raw numerical parity. The library's separate oracle suite checks bit-exact Alien target and GC parity.

Timings include workspace creation and objective calls, but exclude compilation, process startup, and Node's two in-process warmup passes. All arms are pinned to the same logical CPU in interleaved rounds. C uses `-O3 -march=native -ffp-contract=fast`, Rust uses `-C opt-level=3 -C target-cpu=native`, and Go uses `GOAMD64=v3`. A separate Clang C11 build must pass `-Wall -Wextra -Werror` and run clean under ASan, UBSan and LSan before timings are recorded.
