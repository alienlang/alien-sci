# Quantitative physiology benchmark

Run from the repository root after `make -j4 compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/physio_pk/run.aln 3 0 3 3
```

The arguments are rounds, pinned logical CPU, measured repetitions, and warm-up repetitions. `CC`, `SAN_CC`, `RUSTC`, `GO`, `NODE`, and `ALIEN_PYTHON_BIN` override tool discovery; choose direct executables and a Python with NumPy. `PHYSIO_BENCH_TMP` can point to a dedicated scratch directory. Node runs 500 warm-up invocations per workload in every process, regardless of the warm-up argument. The runner rotates arm order, excludes startup and compilation, validates every checksum, and writes [raw samples and medians](results.json) only after all arms and Clang C11 ASan/UBSan/LSan pass.

## Matched workloads

- **Population PK + PD:** 2,000 deterministic two-compartment subjects, 64 samples each, four instantaneous central doses at 0, 4, 8 and 12. Each sample sums all doses administered so far via the two exact modal exponentials. The checksum adds the concentration plus its direct Hill response (EC50 0.7, Hill exponent 2) at each sample.
- **Windkessel:** 500 three-element RCR circuits on the same 512-interval zero-order-held triangular ejection waveform. Each arm solves the scalar affine periodic fixed point, evolves the cycle and computes the exact periodic MAP from resistance times mean flow. The checksum covers MAP and all 513 right-sided pressures, including the independently evolved endpoint.
- **HH f-I:** 40 constant current levels (0 through 19.5 in steps of 0.5 microampere/cm²), 4,000 steps at 0.01 ms from the same classical HH resting state. Each step makes a Rush-Larsen half-gate advance, a Crank-Nicolson voltage update, and a second half-gate advance. The checksum covers all voltage samples (offset by 100 mV) and adds 10,000,000 for each upward 0 mV crossing.

All arms use binary64 state and accumulate the integer `floor(10000*x + 0.5)` checksum in native word widths. Node uses `Number`, where every checksum intermediate here is an exact integer. NumPy batches independent cases, not the time recurrence. The Alien timings include public API validation and output materialization; the baselines stream the same checksum when possible. Thus these are end-to-end workload measurements, not comparisons of a single math primitive.

Flags: Alien `-O2 --strict-types`, GCC `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, Go `GOAMD64=v3` with `CGO_ENABLED=0`, warmed Node and single-worker NumPy.
