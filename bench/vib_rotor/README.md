# Structural vibration and rotordynamics benchmarks

Run `./bench/vib_rotor/run.aln` from the repository root with `build/alien` and `alien-run` available. See [results.json](results.json) for the medians, five individual samples per arm, tool versions, core affinity, host load and verified checksums. Set `ALIEN_VIB_ROTOR_CPU` for an idle allowed CPU and `ALIEN_PYTHON_BIN` for a Python interpreter with NumPy. `ALIEN_CC` and `ALIEN_SANITIZER_CC` select GCC and Clang, respectively. The runner rotates arm order, excludes startup and fixture generation from timing, and only publishes after all digests match the sanitized baseline.

- **Campbell poles:** Five consistent Timoshenko elements connect six nodes with 24 lateral DOFs. An anisotropic bearing at each end and one rigid disk give a nonsymmetric speed-dependent problem. Compute the positive-imaginary poles of 40 real 48-by-48 companions from 60 to 2,400 RPM using Householder reduction and implicit double-shift Francis QR. The timed slice is the pole sweep, not the mode-shape recovery or branch tracking in the public Campbell API.
- **Synchronous FRF:** Solve one 24-by-24 interleaved complex system at each of 2,000 angular frequencies, from 10 to 1,009.5 rad/s. Include the synchronous gyro term and rotating force phasor. All arms use the same maximum-component partial pivoting with original-row scale checks, augmented right-hand side and scaled back substitution; the checksum includes every complex displacement lane.
- **Smallwood SRS:** Evaluate 100 natural frequencies from 10 to 406 Hz against 4,096 deterministic sawtooth samples at 2,048 Hz and damping ratio 0.05. Use the same differenced ramp-invariant recurrence and include maximax, positive and negative magnitudes in the checksum.

Every arm uses scalar binary64 operations; Python uses NumPy to load the shared matrices and prepare samples, then the same scalar kernels. The Alien arm retains the production kernels' input checks and allocation behavior; standalone baselines use known dimensions and reusable scratch. Node warms each kernel with 600 calls and uses `Math.imul` for the unsigned 32-bit checksum, not BigInt. No baseline delegates the numerical kernels to a different language or calls a BLAS/LAPACK solver. Numerical coverage of the public APIs, including branch tracking and the independently derived oracles, is in `./tests/run_pkg_test.aln vib_rotor`.

## Verified Results (`results.json`, CPU 136, 7 Rounds, GCC 15.2.1, Clang 21.1.0 ASan+UBSan+LSan Clean, 3/3 `#1`)

All 18 arms have `med/min <= 1.021` (max Alien `1.014`):

- **Campbell poles (`#1` overall):** Alien **`8.11 ms`** vs C `8.83 ms` (**1.09x**), Rust `14.12 ms` (**1.74x**), Go `16.43 ms` (**2.03x**), Node `24.03 ms` (**2.96x**), Python/NumPy `1,422.52 ms` (**175.5x**).
- **Synchronous FRF (`#1` overall):** Alien **`9.81 ms`** vs C `10.65 ms` (**1.09x**), Rust `16.05 ms` (**1.64x**), Go `32.89 ms` (**3.35x**), Node `43.76 ms` (**4.46x**), Python/NumPy `3,154.52 ms` (**321.5x**).
- **Smallwood SRS (`#1` overall):** Alien **`1.74 ms`** vs Rust `1.80 ms` (**1.04x**), C `1.93 ms` (**1.11x**), Node `1.94 ms` (**1.12x**), Go `2.10 ms` (**1.21x**), Python/NumPy `120.26 ms` (**69.3x**).
