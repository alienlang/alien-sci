# Gaussian process and Bayesian optimization benchmark

Run from the repository root after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ALIEN_GP_CPU=0 ./bench/gp_bo/run.aln
```

Select an available logical CPU with `ALIEN_GP_CPU` and 3 to 15 interleaved repetitions with `ALIEN_GP_ROUNDS`. Optional tool overrides are `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, and `ALIEN_PYTHON_BIN`. Python must be able to import NumPy. The runner reports a missing tool rather than producing an incomplete comparison.

- **`exact`:**
  - **Shared computation:** `N=256, D=8` Matérn-5/2 ARD regression, Cholesky solve and analytical LML gradients, 15 accepted L-BFGS steps with six history pairs, strong Wolfe search and a feasible Armijo fallback
  - **Checksum fields:** Final LML and weighted gradient sum, each rounded in `0.01` units, then accepted steps
- **`sparse`:**
  - **Shared computation:** `N=4096, M=64, D=4` whitened Titsias VFE fit with Cholesky of B and 16 latent predictions
  - **Checksum fields:** ELBO, weighted mean sum, and weighted variance sum in `1e-6` units
- **`branin`:**
  - **Shared computation:** 35 objective evaluations on 2D Branin-Hoo, deterministic Halton starts, projected coordinate search of Log-EI and local trust boxes
  - **Checksum fields:** Best actually observed function value in `1e-5` units, then evaluation count

The six arms use the same fixtures, kernels, noise, optimization budgets, and numerical objectives. The exact fixture depends on all eight coordinates and includes deterministic bounded observation noise, keeping the tuning workload away from degenerate infinitely long lengthscales. C, Rust, Go and V8 compile or execute a shared scalar reference emitted to scratch; Python uses the same reference, with NumPy implementations of dense primitives. The Alien arm uses the package APIs. The checksum is exact after rounding, not a claim of identical floating-point arithmetic across implementations. The numerical oracle suite independently checks predictions, gradients and tail accuracy at tighter tolerances.

Timings are median in-process millisecond samples on the same pinned CPU, with one numerical thread, no compiler or interpreter startup in the measurement, and two additional in-process V8 warmups. The runner records `uptime` before and after timing. Each workload first runs under C ASan, UBSan, and LSan; every measured sample must match that run's checksum. C uses `-O3 -march=native -ffp-contract=off`; Rust uses `-C opt-level=3 -C target-cpu=native`.

## Latest Results (`results.json`, 5 Interleaved Rounds, Median Compute ms)

- **`exact` (`-2618:533:15`):**
  - **Alien `-O2` (ms):** **95.57** (#1, 6.45x faster than C)
  - **C `-O3` (ms):** 616.73
  - **Rust `-O3` (ms):** 643.21
  - **Go (ms):** 765.76
  - **Node V8 (ms):** 753.92
  - **Python/NumPy (ms):** 1265.97
- **`sparse` (`-5226694233:34406827:15634780`):**
  - **Alien `-O2` (ms):** **8.87** (#1, 2.20x faster than C)
  - **C `-O3` (ms):** 19.52
  - **Rust `-O3` (ms):** 22.85
  - **Go (ms):** 27.67
  - **Node V8 (ms):** 37.15
  - **Python/NumPy (ms):** 53.47
- **`branin` (`39789:35`):**
  - **Alien `-O2` (ms):** **5.52** (#1 across all 6 arms)
  - **C `-O3` (ms):** 5.67
  - **Rust `-O3` (ms):** 5.94
  - **Go (ms):** 9.29
  - **Node V8 (ms):** 13.76
  - **Python/NumPy (ms):** 500.41
