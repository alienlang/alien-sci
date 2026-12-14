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

## Latest Verified Results (`results.json`, CPU 0, 7 Rounds, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan Clean)

- **3/3 (`100%`) `#1` clean sweep across all six languages:**
  - **Turbofan (25,000 points):** Alien **1.97 ms** (**2.17x** vs C `4.27 ms`, **2.20x** vs Rust `4.34 ms`, **3.98x** vs Node `7.85 ms`, **6.83x** vs Go `13.47 ms`, **37.75x** vs Python/NumPy `74.43 ms`).
  - **Axial stack (5,000 x 12 stages):** Alien **1.51 ms** (**1.13x** vs Rust `1.70 ms`, **1.19x** vs C `1.80 ms`, **3.48x** vs Node `5.26 ms`, **3.98x** vs Go `6.01 ms`, **37.26x** vs Python/NumPy `56.29 ms`).
  - **Nozzle map (20,000 pairs):** Alien **18.15 ms** (**2.23x** vs C `40.54 ms`, **2.38x** vs Rust `43.21 ms`, **3.03x** vs Go `54.93 ms`, **3.73x** vs Node `67.75 ms`, **63.43x** vs Python/NumPy `1,151.47 ms`).
