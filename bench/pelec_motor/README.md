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

## Latest Verified Results (`results.json`, CPU 66, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms have `med/min <= 1.065` (max Alien `1.050`), and Alien sweeps **3/3 (`100%`) `#1`** across all six languages (`3.43x` equal-suite geomean vs best native):

- **20,000 converter points (`#1` overall):** Alien **25.06 ms** (**4.73x** vs Rust `118.47 ms`, **5.90x** vs C `147.89 ms`, **11.77x** vs Python/NumPy `294.98 ms`, **12.56x** vs Go `314.71 ms`, **88.43x** vs Node `2,216.43 ms`).
- **50,000 inverter angles (SVPWM + Clarke/Park, `#1` overall):** Alien **2.63 ms** (**1.24x** vs C `3.27 ms`, **1.39x** vs Rust `3.67 ms`, **1.61x** vs Node `4.23 ms`, **2.01x** vs Go `5.30 ms`, **3.08x** vs Python/NumPy `8.10 ms`).
- **15,000 IPMSM pairs (`#1` overall):** Alien **8.93 ms** (**6.89x** vs C `61.50 ms`, **6.97x** vs Rust `62.25 ms`, **7.40x** vs Node `66.07 ms`, **7.42x** vs Python/NumPy `66.22 ms`, **10.30x** vs Go `91.99 ms`).
