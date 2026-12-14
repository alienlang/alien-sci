# Power electronics and electric machines benchmark

From the repository root, with the native Alien tools on `PATH`:

```sh
./bench/pelec_motor/run.aln "$scratch_parent" "$logical_cpu" 5
```

The runner accepts `PELEC_CC`, `PELEC_CLANG`, `PELEC_RUSTC`, `PELEC_GO`, `PELEC_NODE`, and `PELEC_PYTHON` executable overrides. Python must have NumPy installed. Clang must have the ASan, UBSan, and LSan runtimes. The optional fourth argument overrides the default [`results.json`](results.json) output path. Scratch binaries go in a new directory under the supplied parent.

All six arms use the same synthetic operating points, binary64 arithmetic, and native 32-bit quantized weighted checksums:

1. **20,000 converter points**: ideal CCM/DCM gain followed by a two- or three-interval periodic orbit. The four topologies use fixed 3×3 or 5×5 affine matrices, 12-term scaled Taylor transitions, a partial-pivot solve and the same safeguarded diode-current bracket. The final orbit must close to less than `1e-13` in every state.
2. **50,000 inverter angles**: centered SVPWM, amplitude-invariant Clarke and Park, and both inverse transforms. Reconstructed stationary voltage and all three round-tripped legs must agree to less than `1e-14`.
3. **15,000 IPMSM speed/torque pairs**: the requested torque's MTPA solution and the speed's current/voltage-constrained maximum motoring point. Efficiency is evaluated at the maximum-torque point, with copper loss only. A requested torque is not treated as feasible merely because it has an unconstrained MTPA solution.

The checksums are `73156029`, `3282902313`, and `4183478859`. The Alien arm calls the typed public library; comparison arms use equivalent numerical kernels with native arrays or batched NumPy. The Alien API also certifies continuous diode admissibility; the comparison arms check endpoint closure without this extra public-API validation. The experiment does not benchmark construction of a transient trajectory or DFT. It reports the median and all raw samples, not process startup or compilation time. Each arm runs one full untimed warmup, and Node runs 500 additional short calls to each kernel without using `BigInt`. The runner rotates arm order, pins one logical CPU per process, uses single-threaded NumPy and Go, records `uptime` around every round, and checks the C arm under Clang's sanitizers before saving data.

## Latest Verified Results (`results.json`, CPU 5, 5 Rounds, GCC 15.2.1, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

- **3/3 (`100%`) `#1` clean sweep across all six languages:**
  - **20,000 converter points:** Alien **94.96 ms** (**1.30x** vs Rust `123.35 ms`, **1.61x** vs C `153.13 ms`, **3.55x** vs Go `337.05 ms`, **3.57x** vs Python/NumPy `339.29 ms`, **35.98x** vs Node median `3,416.87 ms` [Node w0 exhibits V8 GC jitter with min `2,658.52 ms`, `28.00x` at Node min; all compiled and Python arms have `med/min <= 1.103`]).
  - **50,000 inverter angles (SVPWM + Clarke/Park):** Alien **3.05 ms** (**1.17x** vs C `3.55 ms`, **1.26x** vs Rust `3.83 ms`, **1.48x** vs Node `4.49 ms`, **1.89x** vs Go `5.75 ms`, **3.38x** vs Python/NumPy `10.29 ms`).
  - **15,000 IPMSM pairs:** Alien **56.32 ms** (**1.15x** vs C `64.60 ms`, **1.15x** vs Rust `64.86 ms`, **1.22x** vs Python/NumPy `68.65 ms`, **1.24x** vs Node `69.85 ms`, **1.70x** vs Go `95.99 ms`).
