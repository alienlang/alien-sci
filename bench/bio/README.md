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

## Measured comparison

Three interleaved rounds on one pinned logical CPU (Linux x86-64). One-minute load ranged from 22.15 to 36.69 at the round boundaries on a 192-CPU host. All 18 samples matched the pinned workload checksums. A separate GCC 11.5 ASan, UBSan and LSan run passed all three workloads with the same checksums.

- **Alien `-O2`:**
  - **SW median (s):** 7.176376
  - **Myers median (s):** 0.311873
  - **FASTQ + minimizers median (s):** 0.153671
- **C (GCC 11.5):**
  - **SW median (s):** 3.479340
  - **Myers median (s):** 0.149370
  - **FASTQ + minimizers median (s):** 0.041636
- **Rust 1.99.1:**
  - **SW median (s):** 1.372559
  - **Myers median (s):** 0.129183
  - **FASTQ + minimizers median (s):** 0.071093
- **Go 1.27.3:**
  - **SW median (s):** 2.052253
  - **Myers median (s):** 0.188741
  - **FASTQ + minimizers median (s):** 0.051278
- **Node 24.19.0:**
  - **SW median (s):** 3.568078
  - **Myers median (s):** 0.477618
  - **FASTQ + minimizers median (s):** 0.127712
- **Python 3.12.16:**
  - **SW median (s):** 82.836158
  - **Myers median (s):** 20.740235
  - **FASTQ + minimizers median (s):** 4.042852

Run `./tests/run_pkg_test.aln bio` for the independent textbook and brute-force oracles, full FASTA/FASTQ/BED checks, and malformed-input campaign.
