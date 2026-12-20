# Fast marching and level-set benchmarks

Run `PATH="$PWD/build:$PATH" ./bench/fmm_levelset/run.aln` from the repository root. The runner requires GCC, Clang with ASan/UBSan/LSan, Rust, Go, Node, Python with NumPy, `taskset`, `uptime`, and `timeout`. `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_BIN` accept alternate tool paths. Set `ALIEN_FMM_CPU` to an available logical CPU (default `0`), `ALIEN_FMM_ROUNDS` to 3-15 (default `3`), or `ALIEN_FMM_JSON` to an alternate output path. `TMPDIR` controls where disposable builds go.

- `fmm`: 256 x 256 heterogeneous speed with obstacles, single corner source, causal second-order Godunov stencil, indexed binary min-heap. The heap is keyed by `(time, cell index)`.
- `fsm`: the same 256 x 256 grid and speed field, with two four-direction Gauss-Seidel cycles (at most eight directional passes). This uses the first-order Godunov stencil, not the second-order marching stencil.
- `weno`: 128 x 128 periodic grid, 40 TVD-RK3 steps of Jiang-Peng HJ-WENO5, with nonzero velocity of opposite signs along the two axes. The initial field and spacings are binary64-exact. The CFL is 0.5.

The [recorded results](results.json) contain medians, individual samples, tool versions, and scheduler `uptime` at both ends. Each arm measures solver wall time, including workspace allocation but excluding fixture construction, process startup, and verification outside the solver. Alien calls its checked public APIs; the other arms use equivalent fixed-size kernels. Python uses packed `array` storage for the sequential front algorithms and NumPy for WENO. Node uses typed arrays and at least 500 calls to each workload before sampling (no BigInt). The comparisons are single-core, with GCC `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3`.

Every sample must have an identical 32-bit checksum over all lanes, in x-fastest order. Quantize as `floor(value * 1e6 + 0.5)` (unreachable sentinel maps to `INT32_MIN`), then XOR each resulting 32-bit word and multiply by 16,777,619 modulo 2^32. This is a quantized numerical cross-check, not a claim of IEEE-bit identity across languages. A separate pure oracle suite hashes the unquantized Alien results across optimization tiers, nursery sizes, and architectures.

## Latest Verified Results (`results.json`, CPU 52, 3 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.024` (max Alien `1.014`), exact 6-language 32-bit checksum parity (`3372420205`, `313451087`, `176243985`), `2.05x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`fmm` (`#1` overall):** Alien **7.342 ms** (**1.31x** vs C `9.610 ms`, **1.44x** Rust `10.557 ms`, **1.80x** Go `13.222 ms`, **2.02x** Node `14.849 ms`, **70.11x** Python `514.73 ms`).
- **`fsm` (`#1` overall):** Alien **5.116 ms** (**1.76x** vs Rust `9.013 ms`, **1.90x** C `9.710 ms`, **2.62x** Go `13.392 ms`, **4.15x** Node `21.236 ms`, **138.04x** Python `706.30 ms`).
- **`weno` (`#1` overall):** Alien **18.12 ms** (**3.73x** vs C `67.55 ms`, **5.30x** Rust `96.10 ms`, **5.88x** Go `106.49 ms`, **9.58x** Node `173.51 ms`, **18.21x** Python `329.83 ms`).
