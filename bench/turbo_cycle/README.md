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

## Open Compiler Optimization Opportunities

- **Turbofan (`5.16 ms` Alien vs `3.89 ms` Rust / `3.90 ms` C, Active WIP):** Axial stack (`1.26 ms`) and nozzle map (`16.30 ms`) rank `#1`. Packing engine constants into a 5-GP `cv` vector with `out` at param 0 and 1-block `put6`/`put7` station stores (written only after all validation checks pass, eliminating 26 `rt_fbip_f64_vec_set` calls per operating point while preserving bit-exact `exp-poly-u` parity and zero leaked lanes on failing points) keeps `turbofan` under matched general five-`pow` thermodynamics. Closing the remaining `1.32x` gap is a compiler opportunity: lowering `f64->bits` and `bits->f64` to raw `movq %xmm, %rax` / `movq %rax, %xmm` instead of boxed `rt_b_f64_to_bits`/`rt_b_bits_to_f64` calls inside `ln-fast-u`/`exp-poly-u`, plus hardware FMA3 without per-op runtime dispatch.
