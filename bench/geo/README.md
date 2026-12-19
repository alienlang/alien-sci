# Computational Geometry 2D Benchmark (`geo`)

Pinned 6-language benchmark comparing Alien `-O2` (`lib/geo*.aln`) against GCC 15.2.1 C `-O3`, Rust `-O`, Go, Node V8, and Python across 5 geometry kernels (`hull`, `pip`, `wkb`, `delaunay`, `rtree`) with C ASan+UBSan+LSan verification.

## Run

```sh
PATH="$PWD/build:$PATH" ALIEN_OUT_JSON=bench/geo/results.json ./bench/geo/run.aln 7 3
```

## Verified Results (`results.json`, Core 54, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan Pass)

Alien sweeps **`5/5 = 100% #1` overall** across all timed arms (all 29 arms `med/min <= 1.084`, max Alien `1.044`, `2.15x` equal-suite geomean vs best native, exact checksum parity across all arms):

- **`hull` (`#1` across all 6 languages):** Alien **`2.63 ms`** beats C `-O3` `21.44 ms` (**8.16x**), Rust `-O` `24.12 ms` (**9.18x**), Go `25.95 ms` (**9.88x**), Node `68.12 ms` (**25.93x**), and Python `591.10 ms` (**225.01x**).
- **`pip` (`#1` across all 6 languages):** Alien **`52.25 ms`** beats C `-O3` `142.89 ms` (**2.73x**), Rust `-O` `163.02 ms` (**3.12x**), Go `275.69 ms` (**5.28x**), Node `337.27 ms` (**6.46x**), and Python `15,973.49 ms` (**305.73x**).
- **`wkb` (`#1` across all 6 languages):** Alien **`6.92 ms`** beats C `-O3` `10.80 ms` (**1.56x**), Rust `-O` `13.31 ms` (**1.93x**), Go `27.66 ms` (**4.00x**), Node `118.28 ms` (**17.10x**), and Python `267.30 ms` (**38.66x**).
- **`delaunay` (`#1` across all 5 timed arms):** Alien **`18.88 ms`** beats Rust `-O` `21.89 ms` (**1.16x**), C `-O3` `23.05 ms` (**1.22x**), Go `27.50 ms` (**1.46x**), and Node `81.52 ms` (**4.32x**).
- **`rtree` (`#1` across all 6 languages):** Alien **`27.17 ms`** beats C `-O3` `31.01 ms` (**1.14x**), Rust `-O` `40.08 ms` (**1.47x**), Go `44.04 ms` (**1.62x**), Node `147.38 ms` (**5.42x**), and Python `1,095.34 ms` (**40.31x**).
