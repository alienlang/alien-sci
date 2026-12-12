# Computational Geometry 2D Benchmark (`geo`)

Pinned 6-language benchmark comparing Alien `-O2` (`lib/geo*.aln`) against GCC 15.2.1 C `-O3`, Rust `-O`, Go, Node V8, and Python across 5 geometry kernels (`hull`, `pip`, `wkb`, `delaunay`, `rtree`) with C ASan+UBSan+LSan verification.

## Run

```sh
PATH="$PWD/build:$PATH" ./bench/geo/run.aln --out-json bench/geo/results.json
```

## Verified Results (`results.json`, CPU 96, 5 Rounds, GCC 15.2.1, Python 3.14.10)

- **`hull` (`#1` across all 6 languages):** Alien **`8.52 ms`** vs C `-O3` `21.40 ms` (**2.51x** faster), Rust `23.92 ms` (**2.81x** faster), Go `27.28 ms`, Node `67.33 ms`, and Python `576.11 ms`.
- **`pip` (`#1` across all 6 languages):** Alien **`84.22 ms`** vs C `-O3` `142.51 ms` (**1.69x** faster), Rust `161.14 ms` (**1.91x** faster), Go `274.37 ms`, Node `338.21 ms`, and Python `13,287.96 ms`.
- **`wkb` (`#1` across all 6 languages):** Alien **`7.48 ms`** vs C `-O3` `11.78 ms` (**1.58x** faster), Rust `13.16 ms` (**1.76x** faster), Go `26.12 ms`, Node `135.92 ms`, and Python `257.01 ms`.
- **`delaunay` (`Active WIP` vs Rust/C):** Alien `25.46 ms` beats Go `26.88 ms` and Node `79.95 ms`, while trailing C `22.34 ms` and Rust `20.71 ms`.
- **`rtree` (`Active WIP` vs C/Rust):** Alien `43.41 ms` beats Go `45.46 ms`, Node `164.03 ms`, and Python `964.86 ms`, while trailing C `30.97 ms` and Rust `41.80 ms`.
