# Geotechnical engineering benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/geotech/run.aln --out-json bench/geotech/results.json
```

The runner pins each arm to one logical CPU (`ALIEN_BENCH_CPU`) and records medians and individual samples from five interleaved rounds. Set `ALIEN_PYTHON_BIN` to a Python interpreter with NumPy if it is not available from the default interpreter. The runner records the host load and checks the C11 Clang ASan, UBSan and LSan build independently. Node performs 512 untimed workload calls before each sample. No arm uses arbitrary-precision arithmetic in a numerical kernel.

- **Slope:** two searches over the same 500 circles with 30 midpoint slices. The first solves Bishop; the second starts from the same Bishop root and solves coupled, constant-shape Morgenstern-Price. Each uses the same terrain, geometry rejection, strength and tolerances. Both quantized minimum factors enter the digest.
- **Stress:** 64×64 receivers and 16 uniformly loaded rectangles. Each arm computes four signed Fadum corner contributions per interaction, sums footings in input order, and hashes the quantized grid. NumPy batches pointwise operations across receivers.
- **Column:** 128 cells in three layers and 500 sampled surcharge steps. Every arm uses a harmonic face law and a split-state Crank-Nicolson/Thomas recurrence and checks the discrete flux balance. The digest covers every cell's final dissipated pressure.

Alien calls the checked public APIs. The comparison arms validate the benchmark's fixed geometry and numerical solves but need no dynamic representation checks for user-provided data. Digests are computed at the same resolution in every arm and must match exactly. Counts describe one workload call, not the number of solver iterations or startup operations.

## Verified Results (`results.json`, CPU 77, 7 Interleaved Rounds, 3/3 `#1`)

Pinned logical CPU `77`, 7 interleaved rounds, GCC 15.2.1 `-O3 -march=native -ffp-contract=fast`, Clang 21.1.0 C ASan+UBSan+LSan clean, `rustc 1.99.1`, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 (all 18 arms `med/min <= 1.046`):

- **`slope` (`#1` overall):** Alien **`1.46 ms`** vs C `3.69 ms` (**2.52x**), Rust `3.79 ms` (**2.59x**), Go `4.06 ms` (**2.78x**), Node `5.06 ms` (**3.45x**), Python/NumPy `187.26 ms` (**127.97x**).
- **`stress` (`#1` overall):** Alien **`4.18 ms`** vs Go `8.74 ms` (**2.09x**), Rust `8.84 ms` (**2.12x**), Node `9.68 ms` (**2.32x**), C `9.98 ms` (**2.39x**), Python/NumPy `12.87 ms` (**3.08x**).
- **`column` (`#1` overall):** Alien **`0.17 ms`** vs Rust `0.97 ms` (**5.65x**), Node `0.98 ms` (**5.70x**), C `1.02 ms` (**5.96x**), Go `1.06 ms` (**6.15x**), Python/NumPy `26.57 ms` (**154.46x**).
