# Queueing, networks, and reliability benchmark

From the repository root, after `make -j4 compiler tools`, run:

```sh
PATH="$PWD/build:$PATH" ./bench/queue_rely/run.aln
```

The runner writes [`results.json`](results.json) by default. Set `ALIEN_BENCH_CPU` to an allowed logical CPU, `ALIEN_BENCH_ROUNDS` to the number of interleaved rounds, and `ALIEN_CC`, `ALIEN_SANITIZER_CC`, `ALIEN_NODE_BIN`, or `ALIEN_PYTHON_BIN` to override tool discovery. The Python arm requires NumPy and SciPy. The runner checks dependencies before use and refuses to write results unless all six checksums agree and the Clang sanitizer run is clean.

- **Markov:** 10,000 configurations through Erlang-B, Erlang-C, minimum staffing, and finite-buffer mode-centered recurrences, with up to 200 servers.
- **Network:** 200 closed 16-station networks with a population of 200, using exact single-class mean-value analysis over load-independent and delay stations.
- **Design:** 2,000 heterogeneous 31-out-of-48 systems with all Birnbaum importances, then 10,000 normal-demand `(Q, r)` policies using the same unsquared first-order equation, root bracket and stopping rule.

All arms use binary64 and the same deterministic case formulas. The exact checksum is the weighted workload total rounded to a multiple of `1e-4`. The numerical oracle suite independently asserts per-model accuracy. Runtime math implementations differ (for example, V8 uses a gamma-series/continued-fraction normal tail and NumPy uses SciPy's `erfc`). Python batches independent configurations across NumPy lanes. V8 uses reusable typed arrays and warms each measured kernel with 512 calls before timing. Timings exclude tool startup, compilation and warmup. The runner records the raw samples and medians, pins each arm to one logical CPU, and records host `uptime` before and after sampling. The Alien arm invokes the checked public APIs.

## Latest Verified Results (`results.json`, CPU 52, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5 / SciPy 1.18.1, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.037` (max Alien `1.028`), exact 6-language checksum parity (`27567947238`, `65822598`, `35753465557`), `5.72x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`markov` (`#1` overall):** Alien **5.482 ms** (**5.56x** vs Rust `30.485 ms`, **5.91x** C `32.376 ms`, **6.82x** Go `37.389 ms`, **8.55x** Node `46.857 ms`, **28.26x** Python/NumPy `154.899 ms`).
- **`network` (`#1` overall):** Alien **0.600 ms** (**5.06x** vs C `3.037 ms`, **5.51x** Rust `3.310 ms`, **8.87x** Go `5.322 ms`, **8.87x** Node `5.323 ms`, **17.56x** Python/NumPy `10.538 ms`).
- **`design` (`#1` overall):** Alien **6.642 ms** (**6.06x** vs Python/NumPy `40.246 ms`, **6.66x** C `44.252 ms`, **7.83x** Rust `52.021 ms`, **9.28x** Go `61.634 ms`, **41.56x** Node `276.071 ms`).
