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

## Latest Verified Results (CPU 153, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **2,000 12-SV WLS/DOP/RAIM epochs (`spp_raim`, `#1` overall):** Alien **41.14 ms** (1.33x faster than Go `54.62 ms`, 1.34x faster than Rust `55.11 ms`, 1.61x faster than C `66.40 ms`).
- **10,000 IMU + 1,000 GNSS ESKF steps (`eskf`, `#1` overall):** Alien **8.54 ms** (1.34x faster than Rust `11.46 ms`, 1.35x faster than C `11.51 ms`, 3.63x faster than Go `30.97 ms`).
- **32,000 GPS LNAV ephemeris propagations (`ephemeris`, Active WIP vs C):** Alien **6.97 ms** (beats Rust `7.50 ms`, Go `12.08 ms`, Node `28.10 ms`, Python `173.71 ms`; vs C `6.37 ms`, 1.09x).

## Open Compiler Optimization Opportunities (Active WIP)

- **Per-call `GnssOrbit` / `f64-vec` allocation and scalar trig (`ephemeris`):** every broadcast evaluation allocates a validated 15-lane `GnssOrbit` plus a 10-lane output `f64-vec` wrapped in `Result` across 32,000 calls, and runs per-field bounds checks against forged vectors. Escape-analyzed struct/vector allocation elision and native multi-value unboxed `f64` returns are Active WIP.
