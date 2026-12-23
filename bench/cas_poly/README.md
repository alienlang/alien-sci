# Exact CAS benchmark

Run from the repository root after `make -j4 tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/cas_poly/run.aln 0 5 --out-json bench/cas_poly/results.json
```

Choose a quiet CPU in the process's affinity mask. The runner rotates arm order, pins each child to that CPU, records uptime and every timed sample, and validates the outputs before writing JSON. Compilers and interpreters can be selected with `CAS_CC`, `CAS_SAN_CC`, `CAS_RUSTC`, `CAS_GO`, `CAS_NODE`, and `CAS_PYTHON`. The sanitizer compiler must have its AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer runtimes installed. Builds and process startup are excluded. Each row measures one complete invocation per workload and includes its checksum; no arms are pre-warmed.

1. **Real roots:** signed primitive Sturm sequences on the square-free part, a strict Cauchy enclosure, and exact dyadic bisection. Isolate every distinct real root of Wilkinson-20 and Mignotte-10 and refine each interval to width at most `2^-64`.
2. **Univariate:** primitive-input Brown subresultant GCD and Bareiss Sylvester determinant for 100 seeded pairs of degree-20 integer polynomials. Report a monic gcd and exact resultant.
3. **Multivariate:** sugar-prioritized Buchberger with product and chain criteria, primitive integer S-polynomial scaling, and monic inter-reduction. Solve cyclic-4 and Katsura-3 in grevlex order, and the circle/tilted-ellipse system in lex order.

All six arms use exact integers and reduced rational coefficients; no `float` is used to determine an algebraic result. Go uses `math/big`, Node uses `BigInt`, and Python uses `int` and `Fraction`. The standalone C11 and Rust BigInt implementations use base-`2^64` limbs. The C arm uses the GCC/Clang 128-bit integer extension and a checked 4,096-bit ceiling; Rust keeps signed 64-bit values inline. The Alien arm exercises the public bounded API, including validation overhead; the other arms operate on the fixed trusted corpus. Integer primitives, container representations, and language-native optimization flags differ between arms. The modular checksum folds ordered canonical numerators, denominators, and delimiters modulo `2147483647`; the JSON SHA-256 hashes the three modular checksums, not the entire coefficient transcript. The separate [CAS oracle suite](../../tests/stdlib/math/cas_groebner_test.aln) pins exact basis coefficients to SymPy and hashes the full exact Sturm endpoints across native build modes and AArch64.

## Latest Verified Results (`results.json`, CPU 84, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15, Clang 21.1.0 C ASan+UBSan+LSan Clean)

All 18 arms `med/min <= 1.075` (max Alien `1.069`), exact 6-language checksum parity (`1987642850`, `1670224347`, `744781999`), `5.06x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`sturm_64` (`#1` overall):** Alien **11.651 ms** (**4.50x** vs Go `52.477 ms`, **7.03x** Rust `81.949 ms`, **9.41x** C `109.665 ms`, **11.36x** Node `132.315 ms`, **12.19x** Python `141.969 ms`).
- **`gcd_resultant_100` (`#1` overall):** Alien **5.698 ms** (**14.24x** vs C `81.157 ms`, **23.11x** Rust `131.680 ms`, **30.48x** Go `173.697 ms`, **37.03x** Node `210.983 ms`, **67.38x** Python `383.910 ms`).
- **`reduced_bases` (`#1` overall):** Alien **0.105 ms** (**2.01x** vs Rust `0.211 ms`, **5.95x** Go `0.625 ms`, **10.10x** C `1.061 ms`, **60.83x** Python `6.388 ms`, **72.48x** Node `7.611 ms`).
