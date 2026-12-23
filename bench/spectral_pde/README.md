# Periodic pseudospectral PDE benchmark

From the repository root, with the native tools built:

```sh
PATH="$PWD/build:$PATH" ALIEN_SPDE_CPU=0 ./bench/spectral_pde/run.aln --out-json bench/spectral_pde/results.json
```

Use `ALIEN_SPDE_CPU` to select an available idle logical CPU. Set `ALIEN_SPDE_ROUNDS` to change the number of timed rounds (default 5, range 3-30). The runner requires `taskset`, a sanitizer-enabled C compiler, Rust, Go, Node, and Python with NumPy. Override commands with `ALIEN_BIN`, `ALIEN_CC`, `ALIEN_GCC`, `ALIEN_SANITIZER_CC`, `ALIEN_RUSTC`, `ALIEN_GO`, `ALIEN_NODE_BIN`, `ALIEN_PYTHON_BIN`, and `ALIEN_OUT_JSON`. For Node and Python, point directly to the runtime executables rather than wrapper scripts. Checked-in pinned measurements live in [`results.json`](results.json).

- **`ns`:**
  - **Workload:** 150 ETDRK4 steps on a 128 × 128 grid, viscosity 0.01, dt 0.01, period 2π in both directions, two interacting vorticity modes
  - **Check energy:** Kinetic energy
- **`ks`:**
  - **Workload:** 400 ETDRK4 steps on a 1024-mode grid, dt 0.025, period 32
  - **Check energy:** Half the squared L2 norm
- **`nls`:**
  - **Workload:** 400 Yoshida fourth-order split steps on a 2048-mode grid, dt 0.0125, period 80, two initially separated counterpropagating bright pulses
  - **Check energy:** Hamiltonian

All arms integrate the same discrete equations and initial fields. Alien also applies one bounded roundoff correction to split-step mass after the last FFT. Both quadratic equations apply the strict 2/3 cutoff before the first step and after each nonlinear evaluation, and skip contour setup on discarded modes. The vorticity arms pack the two real derivatives of a field into a single complex inverse FFT. C, Rust, Go, and Node use standalone radix-2 complex FFTs with cache-tiled transposes, reusable scratch, and unit-stride butterflies on both axes. Direction-specific twiddles and stage strides are selected outside the butterfly loop. GCC uses `-O3 -march=native -fcx-limited-range` to inline finite complex arithmetic without dynamic NaN/Inf recovery. NumPy uses pocketfft and Alien uses the read-only `num.fft` API. The comparison includes each implementation's required setup, not just the steady-state inner loop.

Reported times are median in-process wall milliseconds: initial sampling, FFT/ETD or split-phase setup, stepping, and the final inverse transform. Process startup, compilation, and diagnostics are excluded. Each program runs on the same logical CPU with numerical libraries restricted to one thread; the first measured arm rotates between rounds. One preliminary checksum round primes the environment; each sample is still a fresh process (including Node's per-process JIT). The harness records `uptime` and runs C under ASan, UBSan, and LSan before timing.

Every sample must match the same field fingerprint and energy. Each physical sample is rounded to the nearest multiple of `1e-6` (ties away from zero), then accumulated modulo 2^32 by `h = h*16777619 + sample`, starting at `2166136261`. NLS interleaves real and imaginary samples. Energy is separately rounded on the same grid. These are cross-language numerical checks, not a claim of bit-identical fields across different FFT implementations. The [library oracles](../../tests/stdlib/math/spectral_pde_test.aln) separately check analytical errors and Alien raw-field SHA-256 parity across optimization modes and ISAs.

## Latest Verified Results (`results.json`, CPU 154, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.061` (max Alien `1.061`), exact 6-language field & energy parity (`2165224548:63464`, `1494381589:7204859`, `892929870:31333334`), `1.77x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **2D Navier-Stokes (`ns`, `#1` overall):** Alien **186.43 ms** (**2.16x** vs NumPy `402.60 ms`, **2.17x** Rust `403.92 ms`, **2.62x** C `488.02 ms`, **3.92x** Go `731.71 ms`, **12.69x** Node `2,365.80 ms`).
- **1D Kuramoto-Sivashinsky (`ks`, `#1` overall):** Alien **15.97 ms** (**1.79x** vs Rust `28.53 ms`, **1.87x** C `29.85 ms`, **3.23x** Go `51.60 ms`, **4.58x** NumPy `73.07 ms`, **11.64x** Node `185.92 ms`).
- **1D Nonlinear Schrodinger (`nls`, `#1` overall):** Alien **41.63 ms** (**1.43x** vs Rust `59.72 ms`, **1.88x** C `78.45 ms`, **2.90x** NumPy `120.54 ms`, **3.22x** Go `134.25 ms`, **7.08x** Node `294.64 ms`).
