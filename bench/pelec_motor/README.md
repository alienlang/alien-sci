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

## Open Compiler Optimization Opportunities

- **50,000 inverter angles (`7.04 ms` vs C `3.30 ms`, Rust `3.59 ms`)**: Each per-angle sample calls seven cross-module public transforms (`pelec-rotor`, `pelec-svpwm`, `pelec-frame`, `pelec-clarke`, `pelec-park-rotor`, `pelec-inverse-park-rotor`, `pelec-inverse-clarke`), allocating ephemeral `Result` and frame/duty/rotor structs on the heap. Cross-module inlining and `(r/Result Struct str)` scalar replacement (SROA) would keep all intermediate coordinates in XMM registers like GCC and Rust.
