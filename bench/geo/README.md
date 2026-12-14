# Computational Geometry 2D Benchmark (`geo`)

Pinned 6-language benchmark comparing Alien `-O2` (`lib/geo*.aln`) against GCC 15.2.1 C `-O3`, Rust `-O`, Go, Node V8, and Python across 5 geometry kernels (`hull`, `pip`, `wkb`, `delaunay`, `rtree`) with C ASan+UBSan+LSan verification.

## Run

```sh
PATH="$PWD/build:$PATH" ./bench/geo/run.aln --out-json bench/geo/results.json
```

## Verified Results (`results.json`, CPU 165, 5 Rounds, GCC 15.2.1, C ASan+UBSan+LSan Pass)

Alien ranks **`#1` overall** on **4/5** kernels (`med/min <= 1.082`, exact checksum parity across all arms):

- **`hull` (`#1` across all 6 languages):** Alien **`8.28 ms`** beats C `-O3` `21.46 ms` (**2.59x**), Rust `-O` `24.26 ms` (**2.93x**), Go `25.32 ms` (**3.06x**), Node `69.94 ms` (**8.45x**), and Python `599.83 ms` (**72.46x**).
- **`pip` (`#1` across all 6 languages):** Alien **`93.71 ms`** beats C `-O3` `143.73 ms` (**1.53x**), Rust `-O` `163.33 ms` (**1.74x**), Go `276.36 ms` (**2.95x**), Node `340.43 ms` (**3.63x**), and Python `16,187.89 ms` (**172.75x**).
- **`rtree` (`#1` across all 6 languages):** Alien **`21.66 ms`** beats C `-O3` `31.16 ms` (**1.44x**), Rust `-O` `40.22 ms` (**1.86x**), Go `44.37 ms` (**2.05x**), Node `156.94 ms` (**7.24x**), and Python `1,086.64 ms` (**50.16x**).
- **`delaunay` (`#1` across all 5 timed arms):** Alien **`20.26 ms`** beats Rust `-O` `21.87 ms` (**1.08x**), C `-O3` `23.20 ms` (**1.14x**), Go `27.81 ms` (**1.37x**), and Node `81.40 ms` (**4.02x**).
- **`wkb` (`Active WIP`, regression under investigation):** Alien **`27.86 ms`** beats Node `113.30 ms` (**4.07x**) and Python `259.92 ms` (**9.33x**), while trailing C `-O3` `11.06 ms`, Rust `-O` `13.36 ms`, and Go `25.91 ms` after an observed regression from `7.10 ms` (`Active WIP`).
