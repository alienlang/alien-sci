# Pure computational number theory benchmark

Run from the repository root after `make -j4 compiler tools`, with `build/` on
`PATH`. Choose an idle logical CPU in the current affinity mask and a scratch
folder you own:

```sh
work=$(mktemp -d)
PATH="$PWD/build:$PATH" ./bench/ntheory/run.aln 0 7 "$work"
```

The runner rotates language order each round, pins every timed process to the
same CPU, and checks all three outputs before writing [results.json](results.json).
Machine uptime and load are captured before and after each round. Process startup,
input decoding, and the sum of the sieve's output are outside the timed regions.
Each workload is single-threaded. Node warms each of its three workloads three
times in the same process before recording a sample.

- **Wheel sieve** to 10,000,000: same odd-only base sieve, mod-30 byte masks,
  4096-byte segments, exact-size count and emission passes. Checksum is the
  number and sum of the emitted primes: `664579:3203324994356`.
- **Lehmer prime count** at 1,000,000,000: each timing includes the 500,000-entry
  domain prefix and the period-30,030 phi table, plus recursive counting.
  The answer is `50847534`.
- **Brent factorization** of 200 distinct 58-bit integers: 160 semiprimes and
  40 three-prime products. The shared [fixture](composites.txt) has four columns:
  `n p q r`, with `r=1` for semiprimes. The factor columns determine split-tree
  termination; they are not used to choose a divisor. All arms use the same
  starting polynomials, 64-step product batches, restart schedule and bounded
  replay. Every split is checked and the sum of all resulting prime leaves is
  `30757403698598`. This isolates the Brent kernel, not general factorization's
  primality, exact-power, or ECM costs.

Alien uses tagged exact arithmetic with a two-limb Montgomery fast path for the
58-bit Brent workload. C and Rust use widened native multiplication, Go uses
`math/bits`, Node uses `Math.imul` and typed arrays for bounded word work and
`BigInt` for Brent, and Python uses built-in integers and packed arrays. C uses
C11 `-O3 -march=native`; Rust uses `-C opt-level=3 -C target-cpu=native`; Go uses
`GOAMD64=v3` and `CGO_ENABLED=0`. An additional Clang C11 build with
`-Wall -Wextra -Werror` and ASan, UBSan and LSan must produce the same checksums.

Optional executable overrides: `NTHEORY_CC`, `NTHEORY_SAN_CC`, `NTHEORY_RUSTC`,
`NTHEORY_GO`, `NTHEORY_NODE`, and `NTHEORY_PYTHON`. The Python version in the
report omits local build suffixes.

## Latest Verified Results (`results.json`, CPU 74, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.125` (max Alien `1.055`), exact 6-language checksum parity (`664579:3203324994356`, `50847534`, `30757403698598`), `1.84x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`wheel(10,000,000)` (`#1` overall):** Alien **7.008 ms** (**1.86x** vs C `13.012 ms`, **1.95x** Rust `13.654 ms`, **2.36x** Go `16.570 ms`, **3.27x** Node `22.930 ms`, **101.91x** Python `714.20 ms`).
- **`pi(1,000,000,000)` (`#1` overall):** Alien **1.470 ms** (**2.54x** vs C `3.739 ms`, **2.71x** Go `3.982 ms`, **2.85x** Rust `4.183 ms`, **3.67x** Node `5.397 ms`, **72.03x** Python `105.88 ms`).
- **`Brent(200)` (`#1` overall):** Alien **3.567 ms** (**1.31x** vs Go `4.670 ms`, **1.33x** Rust `4.748 ms`, **1.34x** C `4.767 ms`, **14.66x** Node `52.30 ms`, **25.78x** Python `91.94 ms`).
