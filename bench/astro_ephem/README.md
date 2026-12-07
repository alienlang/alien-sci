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
[`astro_time.aln`](../../lib/exp/astro_time.aln) and
[`astro_ephem.aln`](../../lib/exp/astro_ephem.aln). See the
[coefficient notices](../../lib/exp/ASTRO-NOTICES.md). NumPy vectorizes across
epochs or observations without changing the terms evaluated. Native arms
use `gcc -O3 -march=native -ffp-contract=fast`, `rustc -C opt-level=3
-C target-cpu=native`, and `GOAMD64=v3`; Node uses binary64 numbers, no BigInt.
Each timed run follows a full warmup. Node additionally warms each workload
with 500 short calls. A checksum is a weighted mean of the returned lanes,
rounded to one part in 10⁶ after aggregation; it is not a substitute for the
independent numerical oracle suite.
