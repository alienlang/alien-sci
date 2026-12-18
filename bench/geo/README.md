# Computational Geometry 2D Benchmark (`geo`)

Pinned 6-language benchmark comparing Alien `-O2` (`lib/geo*.aln`) against GCC 15.2.1 C `-O3`, Rust `-O`, Go, Node V8, and Python across 5 geometry kernels (`hull`, `pip`, `wkb`, `delaunay`, `rtree`) with C ASan+UBSan+LSan verification.

## Run

```sh
PATH="$PWD/build:$PATH" ALIEN_OUT_JSON=bench/geo/results.json ./bench/geo/run.aln 7 3
```

## Verified Results (`results.json`, Core 3, 7 Rounds, GCC 15.2.1, C ASan+UBSan+LSan Pass)

Alien sweeps **`5/5 = 100% #1` overall** across all timed arms (all-arm worst `med/min <= 1.098`, exact checksum parity across all arms):

- **`hull` (`#1` across all 6 languages):** Alien **`9.09 ms`** beats C `-O3` `24.74 ms` (**2.72x**), Rust `-O` `28.57 ms` (**3.14x**), Go `31.24 ms` (**3.44x**), Node `83.90 ms` (**9.23x**), and Python `681.21 ms` (**74.97x**).
- **`wkb` (`#1` across all 6 languages):** Alien **`8.26 ms`** beats C `-O3` `12.10 ms` (**1.47x**), Rust `-O` `14.97 ms` (**1.81x**), Go `28.84 ms` (**3.49x**), Node `137.63 ms` (**16.67x**), and Python `295.24 ms` (**35.76x**).
- **`pip` (`#1` across all 6 languages):** Alien **`107.36 ms`** beats C `-O3` `162.16 ms` (**1.51x**), Rust `-O` `192.36 ms` (**1.79x**), Go `322.01 ms` (**3.00x**), Node `399.76 ms` (**3.72x**), and Python `17,955.39 ms` (**167.25x**).
- **`rtree` (`#1` by median across all 6 languages, near-tie vs C):** Alien **`34.33 ms`** leads C `-O3` `35.37 ms` (`1.03x` by median; C's fastest sample `33.91 ms` is below Alien's median), Rust `-O` `45.71 ms` (**1.33x**), Go `51.40 ms` (**1.50x**), Node `182.37 ms` (**5.31x**), and Python `1,284.08 ms` (**37.41x**).
- **`delaunay` (`#1` across all 5 timed arms):** Alien **`22.42 ms`** beats Rust `-O` `25.79 ms` (**1.15x**), C `-O3` `26.18 ms` (**1.17x**), Go `31.69 ms` (**1.41x**), and Node `96.67 ms` (**4.31x**).
