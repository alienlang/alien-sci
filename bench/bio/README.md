# Bioinformatics suite benchmark

Run from the repository root after `make -j4 compiler tools`, with `build/` on `PATH`:

```sh
./bench/bio/run.aln "${TMPDIR:-/tmp}" 2 3
```

Replace `2` with an idle logical CPU in the process affinity mask. The runner needs Linux `taskset`, `timeout`, `uptime`, `mktemp`, GCC, Rust, Go, Node, and Python. It chooses `/usr/bin` tools before `PATH`. Override executables with `BIO_CC`, `BIO_SAN_CC`, `BIO_RUSTC`, `BIO_GO`, `BIO_NODE`, and `BIO_PYTHON`. All inputs and executables are created in a fresh directory under the supplied scratch parent. No packages, network, or real sequencing data are required.

- **Affine Smith-Waterman:**
  - **Input:** 200 pairs of 1,000 bases, with substitutions, an insertion, and a deletion
  - **Checked output:** Score, both coordinate ranges, all backward traceback RLE tokens, and aligned column count
- **Myers edit distance:**
  - **Input:** 2,000 pairs of 1,000 bases
  - **Checked output:** Exact global distance and reference endpoint
- **FASTQ + minimizers:**
  - **Input:** 10,000 reads of 1,000 bases (10 Mbp), including lowercase and ambiguous bases
  - **Checked output:** Header and read lengths, endpoint quality bytes, every canonical minimizer's position, key and strand

The executable arms emit workload durations in nanoseconds and a 32-bit FNV-style transcript checksum for each workload. The runner rejects any sample that does not match all three pinned checksums (`2144810368`, `1694828407`, `3905857789`). It rotates the starting arm each round and records host load before and after each round. Median calculations exclude compilation, fixture generation, interpreter startup, and loading fixture files. Time includes aligning and tracing back, decoding and validating the FASTQ fixture, rolling window extraction, and accumulating the output checksums.

The C arm is built with `-O3 -march=native`, Rust with `opt-level=3` and `target-cpu=native`, Go with the default optimizing compiler, and Alien with `-O2`. The C sanitizer build reruns all workloads with ASan, UBSan, and LSan. Myers uses 60-bit blocks except on Node, which uses 30-bit blocks to stay in its native integer operators. The baseline programs implement the four-line benchmark FASTQ subset and specialize to the fixed fixture dimensions; the Alien arm calls the general-purpose APIs. Some baselines reuse traceback scratch and fold runs directly into the checksum; Alien returns a standalone CIGAR and minimizer records. This is an implementation comparison on one fixture, not a comparison with Parasail, minimap2, Biopython, or BioRust.

## Measured comparison (`results.json`)

Five interleaved rounds on pinned logical CPU `74` (Linux x86-64, compiled & Python arms `med/min <= 1.012`, max Alien `1.011`, Node `fastq_minimizers` `1.152` disclosed, `2.90x` equal-suite geomean vs best native). All 18 arm-workload medians matched the pinned workload checksums. A separate Clang 21.1.0 ASan, UBSan, and LSan run passed all three workloads with the same checksums.

- **Alien `-O2` (`3/3 = 100% #1` across all 6 arms; algorithmic difference on `sw` disclosed below):**
  - **SW median (ms):** **191.12** (`#1` across all 6 arms via 32-way AVX-512BW striped DP in Alien vs scalar DP in C/Rust/Go baselines: **7.72x** Rust `1,475.34 ms`, **11.58x** Go `2,212.82 ms`, **12.28x** C `2,346.55 ms`, **21.27x** Node `4,064.25 ms`, **486.16x** Python `92,914.07 ms`)
  - **Myers median (ms):** **66.12** (`#1` across all 6 arms: **2.32x** Rust `153.36 ms`, **2.50x** C `165.07 ms`, **3.03x** Go `200.54 ms`, **8.14x** Node `538.21 ms`, **362.77x** Python `23,987.24 ms`)
  - **FASTQ + minimizers median (ms):** **37.61** (`#1` across all 6 arms: **1.36x** C `51.13 ms`, **1.70x** Go `63.93 ms`, **2.35x** Rust `88.55 ms`, **4.05x** Node `152.26 ms`, **109.14x** Python `4,105.34 ms`)
- **C (GCC 15.2.1):**
  - **SW median (ms):** 2346.55
  - **Myers median (ms):** 165.07
  - **FASTQ + minimizers median (ms):** 51.13
- **Rust 1.99.1:**
  - **SW median (ms):** 1475.34
  - **Myers median (ms):** 153.36
  - **FASTQ + minimizers median (ms):** 88.55
- **Go 1.27.3:**
  - **SW median (ms):** 2212.82
  - **Myers median (ms):** 200.54
  - **FASTQ + minimizers median (ms):** 63.93
- **Node 24.19.0:**
  - **SW median (ms):** 4064.25
  - **Myers median (ms):** 538.21
  - **FASTQ + minimizers median (ms):** 152.26
- **Python 3.12.15:**
  - **SW median (ms):** 92914.07
  - **Myers median (ms):** 23987.24
  - **FASTQ + minimizers median (ms):** 4105.34

Run `./tests/run_pkg_test.aln bio` for the independent textbook and brute-force oracles, full FASTA/FASTQ/BED checks, and malformed-input campaign.
