# Fast marching and level-set benchmarks

Run `PATH="$PWD/build:$PATH" ./bench/fmm_levelset/run.aln` from the repository root. The runner requires GCC, Clang with ASan/UBSan/LSan, Rust, Go, Node, Python with NumPy, `taskset`, `uptime`, and `timeout`. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_BIN` accept alternate tool paths. Set `ALIEN_FMM_CPU` to an available logical CPU (default `0`), `ALIEN_FMM_ROUNDS` to 3-15 (default `3`), or `ALIEN_FMM_JSON` to an alternate output path. `TMPDIR` controls where disposable builds go.

- `fmm`: 256 x 256 heterogeneous speed with obstacles, single corner source, causal second-order Godunov stencil, indexed binary min-heap. The heap is keyed by `(time, cell index)`.
- `fsm`: the same 256 x 256 grid and speed field, with two four-direction Gauss-Seidel cycles (at most eight directional passes). This uses the first-order Godunov stencil, not the second-order marching stencil.
- `weno`: 128 x 128 periodic grid, 40 TVD-RK3 steps of Jiang-Peng HJ-WENO5, with nonzero velocity of opposite signs along the two axes. The initial field and spacings are binary64-exact. The CFL is 0.5.

The [recorded results](results.json) contain medians, individual samples, tool versions, and scheduler `uptime` at both ends. Each arm measures solver wall time, including workspace allocation but excluding fixture construction, process startup, and verification outside the solver. Alien calls its checked public APIs; the other arms use equivalent fixed-size kernels. Python uses packed `array` storage for the sequential front algorithms and NumPy for WENO. Node uses typed arrays and at least 500 calls to each workload before sampling (no BigInt). The comparisons are single-core, with GCC `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`.

Every sample must have an identical 32-bit checksum over all lanes, in x-fastest order. Quantize as `floor(value * 1e6 + 0.5)` (unreachable sentinel maps to `INT32_MIN`), then XOR each resulting 32-bit word and multiply by 16,777,619 modulo 2^32. This is a quantized numerical cross-check, not a claim of IEEE-bit identity across languages. A separate pure oracle suite hashes the unquantized Alien results across optimization tiers, nursery sizes, and architectures.

## Latest Verified Results (`results.json`, CPU 50, 5 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.042` (max Alien `1.042`), exact 6-language 32-bit checksum parity (`3372420205`, `313451087`, `176243985`), `1.87x` equal-suite geomean vs best native (`2/3 #1` + 1 within-3% near-tie):

- **`fsm` (`#1` overall):** Alien **5.109 ms** (**1.78x** vs Rust `9.114 ms`, **1.91x** C `9.780 ms`, **2.66x** Go `13.586 ms`, **4.14x** Node `21.168 ms`, **139.60x** Python `713.20 ms`).
- **`weno` (`#1` overall):** Alien **17.97 ms** (**3.75x** vs C `67.30 ms`, **5.27x** Rust `94.76 ms`, **5.91x** Go `106.19 ms`, **9.55x** Node `171.63 ms`, **18.02x** Python `323.86 ms`).
- **`fmm` (within-3% near-tie with C):** Alien **9.835 ms** (min `9.441 ms`) beats Rust `10.342 ms` (**1.05x**), Go `13.157 ms` (**1.34x**), Node `15.168 ms` (**1.54x**), and Python `519.97 ms` (**52.87x**), within `+2.4%` (`0.98x`) of C `9.600 ms`.
