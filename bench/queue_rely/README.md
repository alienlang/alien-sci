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
