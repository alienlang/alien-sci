# Turbomachinery benchmarks

This compares single-threaded, scalar binary64 kernels in Alien, C, Rust, Go, Node, and Python/NumPy. It is a design-point comparison, not a comparison against pyCycle or GasTurb's component maps or fluid property databases.

- **Turbofan:** 25,000 civil high-bypass operating points. Vary Mach, overall pressure ratio, bypass ratio, and turbine inlet temperature. Solve the diffuser, fan, compressor, burner, single-shaft turbine, and ideally expanded bypass and core exhausts. Consume the station results, shaft work, thrust, TSFC, and efficiencies. Mechanical jet power is thrust power plus the wake kinetic power relative to ambient air, including the fuel mass in the core exhaust.
- **Axial stack:** 5,000 compressor speedline points, each with 12 polytropic stages. Keep packed stagnation temperature, pressure ratio, and two relative Mach numbers per stage. Consume all 48 lanes along with Lieblein diffusion, overall pressure ratio, work, and equivalent isentropic efficiency.
- **Nozzle map:** 20,000 exit-area and back-pressure pairs. Classify the operating point and solve the applicable area-Mach roots and internal shock. Consume the regime, exit and throat states, mass flow, and shock diagnostics. The separate analytical test suite pins the exactly adapted regime and the two branch roots near Mach 1.

Each arm uses the same scalar formulas, iteration bounds, fixture indexing, and digest scales. Implementations use their own square root and libm functions. Python uses a NumPy binary64 buffer for the packed stage rows, not a vectorized algorithm that does different work. Node uses `Number` and 32-bit integer multiplication, not `BigInt`. All arms exclude startup and warm-up from timings; Node warms each kernel with 4,096 calls. Each measured point contributes a rounded scalar score to a rolling unsigned-32 checksum. All three checksums must match an independently executed C11 sanitizer build before the runner writes [results.json](results.json). Timing includes output construction or storage, scoring, and language-level overhead; the native baselines can optimize away objects that do not escape.

## Reproduce

From the repository root, put the built tools on `PATH` and choose an idle CPU allowed by your affinity mask:

```sh
PATH="$PWD/build:$PATH" \
ALIEN_TURBO_CPU=0 \
ALIEN_PYTHON_BIN=python3 \
./bench/turbo_cycle/run.aln
```

Optional overrides: `ALIEN_CC` for GCC, `ALIEN_SANITIZER_CC` for a Clang with sanitizer runtimes, `ALIEN_NODE_BIN` for a direct Node executable, `ALIEN_TURBO_ROUNDS` (default 7), and `ALIEN_TURBO_OUT` (default `bench/turbo_cycle/results.json`). Use Python with NumPy installed. The runner uses GCC `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and `GOAMD64=v3`. It builds C separately with Clang's address, undefined-behavior, and leak sanitizers. The result records every sample and host uptime before and after the pinned measurement rounds.

## Latest Verified Results (`results.json`, CPU 74, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.054` (max Alien `1.049`), exact 6-language checksum parity (`1962945737`, `3152450609`, `4172041775`), `5.70x` equal-suite geomean vs best native (`3/3 = 100% #1` clean sweep across all six languages):

- **Turbofan (25,000 points, `#1` overall):** Alien **1.124 ms** (**3.49x** vs C `3.922 ms`, **3.52x** vs Rust `3.954 ms`, **6.04x** vs Node `6.791 ms`, **10.42x** vs Go `11.717 ms`, **55.68x** vs Python/NumPy `62.584 ms`).
- **Axial stack (5,000 x 12 stages, `#1` overall):** Alien **0.493 ms** (**3.03x** vs Rust `1.493 ms`, **3.26x** vs C `1.606 ms`, **7.87x** vs Node `3.876 ms`, **11.03x** vs Go `5.431 ms`, **94.14x** vs Python/NumPy `46.364 ms`).
- **Nozzle map (20,000 pairs, `#1` overall):** Alien **2.250 ms** (**17.46x** vs C `39.283 ms`, **18.62x** vs Rust `41.894 ms`, **22.60x** vs Go `50.854 ms`, **25.93x** vs Node `58.346 ms`, **428.43x** vs Python/NumPy `963.907 ms`).
