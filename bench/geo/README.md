# Computational Geometry 2D Benchmark (`geo`)

Pinned 6-language benchmark comparing Alien `-O2` (`lib/geo*.aln`) against GCC 15.2.1 C `-O3`, Rust `-O`, Go, Node V8, and Python across 5 geometry kernels (`hull`, `pip`, `wkb`, `delaunay`, `rtree`) with C ASan+UBSan+LSan verification.

## Run

```sh
PATH="$PWD/build:$PATH" ALIEN_OUT_JSON=bench/geo/results.json ./bench/geo/run.aln 5 160
```

## Verified Results (`results.json`, CPU 160, 5 Rounds, GCC 15.2.1, C ASan+UBSan+LSan Pass)

Alien sweeps **`5/5 = 100% #1` overall** across all timed arms (all-arm worst `med/min <= 1.115`, Alien worst `1.034`, exact checksum parity across all arms):

- **`hull` (`#1` across all 6 languages):** Alien **`8.22 ms`** beats C `-O3` `20.75 ms` (**2.52x**), Rust `-O` `23.58 ms` (**2.87x**), Go `25.57 ms` (**3.11x**), Node `66.66 ms` (**8.11x**), and Python `592.22 ms` (**72.06x**).
- **`wkb` (`#1` across all 6 languages):** Alien **`7.16 ms`** beats C `-O3` `11.01 ms` (**1.54x**), Rust `-O` `13.22 ms` (**1.85x**), Go `27.10 ms` (**3.78x**), Node `109.47 ms` (**15.29x**), and Python `258.95 ms` (**36.16x**).
- **`pip` (`#1` across all 6 languages):** Alien **`93.70 ms`** beats C `-O3` `143.55 ms` (**1.53x**), Rust `-O` `164.63 ms` (**1.76x**), Go `272.26 ms` (**2.91x**), Node `339.79 ms` (**3.63x**), and Python `16,251.36 ms` (**173.44x**).
- **`rtree` (`#1` across all 6 languages):** Alien **`28.79 ms`** beats C `-O3` `31.50 ms` (**1.09x**), Rust `-O` `40.22 ms` (**1.40x**), Go `44.98 ms` (**1.56x**), Node `165.35 ms` (**5.74x**), and Python `1,096.44 ms` (**38.08x**).
- **`delaunay` (`#1` across all 5 timed arms):** Alien **`20.96 ms`** beats Rust `-O` `22.30 ms` (**1.06x**), C `-O3` `23.74 ms` (**1.13x**), Go `27.82 ms` (**1.33x**), and Node `89.03 ms` (**4.25x**).
