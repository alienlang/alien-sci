# Civil GNSS navigation benchmark

Run from the repository root after building the Alien compiler and tools:

```sh
PATH="$PWD/build:$PATH" ALIEN_PYTHON_BIN=python3 ./bench/gnss_nav/run.aln
```

The runner needs Python 3.11+ with NumPy, GCC, Clang with sanitizers, Rust, Go,
Node, `taskset`, and the standard Linux developer tools. `ALIEN_GNSS_CPU` selects
an allowed logical CPU; `ALIEN_GNSS_ROUNDS` defaults to five.

- **Ephemeris:** 1,000 epochs × 32 decoded LNAV broadcasts. Each iteration
  solves Kepler's equation, applies all six harmonics, and emits rotating ECEF
  position and analytic velocity plus the relativistic clock bias and drift.
- **SPP/DOP/RAIM:** 2,000 cold-start, 12-satellite epochs with unequal
  observation variances. Each epoch generates code with the implicit Sagnac
  range and fits position and clock using an incremental Givens QR. Every
  twentieth epoch has a 50 m code fault. The runner checks that all 100 faults
  are isolated and reports unweighted DOP on the final retained geometry.
- **INS/GNSS:** 10,000 IMU samples and 1,000 GNSS fixes in a fixed NED frame.
  All arms run the 9-state midpoint mechanization, covariance prediction,
  Cholesky innovation solve, Joseph correction, and SO(3) reset, then digest
  the complete trajectory and the final covariance diagonal.

[`alien_arm.aln`](alien_arm.aln) uses the checked library APIs. The comparison
arms use trusted, fixed fixtures. [`baseline.py`](baseline.py) is the readable
numeric reference and Python arm, using NumPy for dense matrix products.
[`emit_baselines.py`](emit_baselines.py) transliterates the same numerical
kernels to standalone C11, Rust, Go and Node in a temporary directory. Go uses
slices rather than copying fixed-size workspaces at call boundaries. The
incoming QR row and triangular scratch are reused in the JavaScript arm's hot
loops. There is no FFI or cross-language dispatch in any measured arm. All arms
use Vermeille's
normal branch of the WGS-84 inverse for the terrestrial receiver sites; the
baseline emits only the branch needed by the fixed geometry.

[`results.json`](results.json) includes the median and all samples, compiler
versions, CPU pin, and uptime at both ends. Build times, tool startup, and
Node's 600 warmup calls per workload are excluded. All six arms must match
all three native-width 32-bit hashes of quantized outputs on every run. The
runner derives the expected hashes by running the full C workloads with
Clang C11 ASan, UBSan and LSan enabled. The separate
[`oracle.py`](oracle.py) computes the high-precision broadcast and atmosphere
unit-test references without using the timed kernels or Alien.
