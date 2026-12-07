# Native interpolation benchmark

Run from the repository root after building the Alien tools:

```sh
scratch=$(mktemp -d)
PATH="$PWD/build:$PATH" ./bench/interp_rbf/run.aln "$scratch" 0 7
```

Use a quiet CPU in your allowed affinity mask instead of `0` if needed. The runner records load before and after each round, rotates arm order, and writes all samples and medians to [`results.json`](results.json) only after all checks pass. Use `ALIEN_PYTHON_BIN` for a Python executable with NumPy and `ALIEN_NODE_BIN` for the actual Node executable. `ALIEN_CC` and `ALIEN_SANITIZER_CC` may select different C compilers if only one comes with sanitizer runtimes.

## Matched workloads

- **1D**: Build not-a-knot cubic and PCHIP fits on the same 10,000 nonuniform knots. Each fit evaluates 200,000 sorted coordinates. All arms use a tridiagonal slope solve or the PCHIP weighted harmonic mean, followed by packed Hermite-to-power coefficients and hinted interval lookup.
- **2D**: Build a not-a-knot bicubic tensor on a 128 by 128 grid using strided one-dimensional solves for the x, y and mixed slope fields. Evaluate value, both first partials, and the mixed partial at 100,000 unsorted coordinates. The evaluators use binary-search brackets and separable Hermite contractions.
- **3D**: Fit thin-plate and cubic radial kernels on the same 400 scattered centers, with `epsilon=1`, smoothing `0.001`, and a complete affine tail. For each kernel, build the row-major saddle-point system, scale its radial block against the polynomial block, equilibrate the rows, solve by partial-pivot Gaussian elimination, and evaluate 20,000 scattered queries. Python uses NumPy for batched arithmetic, not a different linear solver.

Fixture preparation, checksum computation, process startup and compilation are outside the timed intervals. All arms time interpolation setup, evaluation, and output allocation. Alien measures the actual checked APIs, including validation. C uses `-O3 -march=native -ffp-contract=fast`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses `GOAMD64=v3` and `CGO_ENABLED=0`; Node warms all workloads twice per process; numerical runtimes use one thread. The separate untimed C build must finish with clean address, undefined-behavior and leak sanitizer diagnostics.

Each output lane is rounded to the nearest 0.001 (ties away from zero) and rolled into a 31-bit checksum in output order. All six arms and the C sanitizer run must match the pinned checksums exactly. This check compares workload output, not binary64 bits across languages; exact binary64 transcript parity across Alien optimization levels, heap modes and ISAs is tested separately.

## Independent accuracy references

[`oracle.py`](oracle.py) prints the checked-in bulk fixtures in [`tests/exp_interp_rbf_test.aln`](../../tests/exp_interp_rbf_test.aln). It uses SciPy's cubic, PCHIP, Akima/Makima, FITPACK bicubic, and named RBF interpolators. SciPy has no Wendland C2 or general polyharmonic-order API; those fixtures use separate NumPy saddle-point solves. The tests also check exact polynomial reproduction, shape preservation, periodic integration, large coordinate shifts, and derivative identities. SciPy and NumPy are not required to run the pure Alien tests.
