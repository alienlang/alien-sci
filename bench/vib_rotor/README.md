# Structural vibration and rotordynamics benchmarks

Run `./bench/vib_rotor/run.aln` from the repository root with `build/alien` and `alien-run` available. See [results.json](results.json) for the medians, five individual samples per arm, tool versions, core affinity, host load and verified checksums. Set `ALIEN_VIB_ROTOR_CPU` for an idle allowed CPU and `ALIEN_PYTHON_BIN` for a Python interpreter with NumPy. `ALIEN_CC` and `ALIEN_SANITIZER_CC` select GCC and Clang, respectively. The runner rotates arm order, excludes startup and fixture generation from timing, and only publishes after all digests match the sanitized baseline.

- **Campbell poles:** Five consistent Timoshenko elements connect six nodes with 24 lateral DOFs. An anisotropic bearing at each end and one rigid disk give a nonsymmetric speed-dependent problem. Compute the positive-imaginary poles of 40 real 48-by-48 companions from 60 to 2,400 RPM using Householder reduction and implicit double-shift Francis QR. The timed slice is the pole sweep, not the mode-shape recovery or branch tracking in the public Campbell API.
- **Synchronous FRF:** Solve one 24-by-24 interleaved complex system at each of 2,000 angular frequencies, from 10 to 1,009.5 rad/s. Include the synchronous gyro term and rotating force phasor. All arms use the same maximum-component partial pivoting with original-row scale checks, augmented right-hand side and scaled back substitution; the checksum includes every complex displacement lane.
- **Smallwood SRS:** Evaluate 100 natural frequencies from 10 to 406 Hz against 4,096 deterministic sawtooth samples at 2,048 Hz and damping ratio 0.05. Use the same differenced ramp-invariant recurrence and include maximax, positive and negative magnitudes in the checksum.

Every arm uses scalar binary64 operations; Python uses NumPy to load the shared matrices and prepare samples, then the same scalar kernels. The Alien arm retains the production kernels' input checks and allocation behavior; standalone baselines use known dimensions and reusable scratch. Node warms each kernel with 600 calls and uses `Math.imul` for the unsigned 32-bit checksum, not BigInt. No baseline delegates the numerical kernels to a different language or calls a BLAS/LAPACK solver. Numerical coverage of the public APIs, including branch tracking and the independently derived oracles, is in `./tests/run_pkg_test.aln vib_rotor`.

## Verified Results (`results.json`, CPU 8, 5 Rounds, GCC 15.2.1, Clang 23.1.3 ASan+UBSan+LSan Clean, 3/3 `#1`)

All 18 arms have `med/min <= 1.067` (max Alien `1.020`, **`1.65x`** [`1.646x`] equal-suite geomean vs best native):

- **Campbell poles (`#1` overall):** Alien **`6.71 ms`** vs C `7.27 ms` (**1.08x**), Rust `11.23 ms` (**1.67x**), Go `13.97 ms` (**2.08x**), Node `19.44 ms` (**2.90x**), Python/NumPy `1,074.99 ms` (**160.2x**).
- **Synchronous FRF (`#1` overall):** Alien **`7.63 ms`** vs C `8.25 ms` (**1.08x**), Rust `15.80 ms` (**2.07x**), Go `26.88 ms` (**3.52x**), Node `34.98 ms` (**4.58x**), Python/NumPy `2,590.98 ms` (**339.5x**).
- **Smallwood SRS (`#1` overall):** Alien **`0.41 ms`** vs Rust `1.55 ms` (**3.81x**), Go `1.66 ms` (**4.09x**), Node `1.69 ms` (**4.16x**), C `1.74 ms` (**4.28x**), Python/NumPy `88.56 ms` (**218.1x**).
