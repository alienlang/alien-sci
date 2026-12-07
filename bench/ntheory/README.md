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
