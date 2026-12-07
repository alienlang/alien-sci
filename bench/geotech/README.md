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
