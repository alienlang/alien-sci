# Positional astronomy benchmark

Run from the repository root after `make compiler tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/astro_ephem/run.aln /tmp 0 5
```

The arguments are an existing scratch parent, a permitted logical CPU, an
optional round count, and an optional output path. The default output is
[`results.json`](results.json). `ASTRO_CC`, `ASTRO_CLANG`, `ASTRO_RUSTC`,
`ASTRO_GO`, `ASTRO_NODE` and `ASTRO_PYTHON` can select alternate installations.
Clang needs its sanitizer runtime; Python needs NumPy. All six arms run on one
pinned logical CPU. The harness rotates their order, records `uptime`, checks
all three integer checksums in every round and runs the C arm with Address,
UndefinedBehavior and Leak Sanitizer before measuring. It does not publish
partial results.

- 50,000 epochs: complete 77-term IAU 2000B nutation and the IAU 2006
  bias/precession plus nutation rotation. The checksum covers both nutation
  values and all nine matrix lanes.
- 20,000 epochs: 60 longitude/distance plus 60 latitude lunar terms and the
  full truncated VSOP87D solar series from the library. Both apparent
  geocentric positions contribute ecliptic and equatorial angles and distance.
- 100,000 ICRS directions: one shared date/site frame (precession, nutation and
  apparent sidereal rotation), then packed azimuth and refracted altitude.

The Alien arm calls the public library. The comparison implementations use
its coefficient snapshot in [`coefficients.txt`](coefficients.txt) and their
native trigonometric functions. The snapshot is ordered as `nut-table`,
`eq-table`, `lunar-lr`, `lunar-b`, and the `vsop-*` blocks (L, B, R), from
[`astro_time.aln`](../../lib/astro_time.aln) and
[`astro_ephem.aln`](../../lib/astro_ephem.aln). See the
[coefficient notices](../../lib/ASTRO-NOTICES.md). NumPy vectorizes across
epochs or observations without changing the terms evaluated. Native arms
use `gcc -O3 -march=native -ffp-contract=fast`, `rustc -C opt-level=3
-C target-cpu=native`, and `GOAMD64=v3`; Node uses binary64 numbers, no BigInt.
Each timed run follows a full warmup. Node additionally warms each workload
with 500 short calls. A checksum is a weighted mean of the returned lanes,
rounded to one part in 10⁶ after aggregation; it is not a substitute for the
independent numerical oracle suite.

## Latest Verified Results (`results.json`, CPU 74, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.030` (max Alien `1.019`), exact 6-language checksum parity (`14985921`, `35440597`, `3178963`), `6.30x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **IAU 2000B nutation + 3x3 precession-nutation (`50,000` epochs, `#1` overall):** Alien **32.28 ms** (**7.21x** vs Rust `232.75 ms`, **7.63x** Python/NumPy `246.35 ms`, **7.81x** C `251.96 ms`, **8.77x** Go `283.21 ms`, **9.47x** Node `305.66 ms`).
- **Meeus 47 Moon + VSOP87D Sun (`20,000` epochs, `#1` overall):** Alien **58.48 ms** (**5.70x** vs Python/NumPy `333.31 ms`, **7.47x** Rust `437.12 ms`, **7.70x** C `450.25 ms`, **9.33x** Node `545.83 ms`, **9.58x** Go `560.11 ms`).
- **ICRS to apparent horizon with refraction (`100,000` directions, `#1` overall):** Alien **2.236 ms** (**4.64x** vs C `10.38 ms`, **4.75x** Rust `10.62 ms`, **6.18x** Python/NumPy `13.82 ms`, **6.73x** Go `15.04 ms`, **7.89x** Node `17.64 ms`).
