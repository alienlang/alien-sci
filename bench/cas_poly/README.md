# Exact CAS benchmark

Run from the repository root after `make -j4 tools`:

```sh
PATH="$PWD/build:$PATH" ./bench/cas_poly/run.aln 0 5 --out-json bench/cas_poly/results.json
```

Choose a quiet CPU in the process's affinity mask. The runner rotates arm order, pins each child to that CPU, records uptime and every timed sample, and validates the outputs before writing JSON. Compilers and interpreters can be selected with `CAS_CC`, `CAS_SAN_CC`, `CAS_RUSTC`, `CAS_GO`, `CAS_NODE`, and `CAS_PYTHON`. The sanitizer compiler must have its AddressSanitizer, UndefinedBehaviorSanitizer, and LeakSanitizer runtimes installed. Builds and process startup are excluded. Each row measures one complete invocation per workload and includes its checksum; no arms are pre-warmed.

1. **Real roots:** signed primitive Sturm sequences on the square-free part, a strict Cauchy enclosure, and exact dyadic bisection. Isolate every distinct real root of Wilkinson-20 and Mignotte-10 and refine each interval to width at most `2^-64`.
2. **Univariate:** primitive-input Brown subresultant GCD and Bareiss Sylvester determinant for 100 seeded pairs of degree-20 integer polynomials. Report a monic gcd and exact resultant.
3. **Multivariate:** sugar-prioritized Buchberger with product and chain criteria, primitive integer S-polynomial scaling, and monic inter-reduction. Solve cyclic-4 and Katsura-3 in grevlex order, and the circle/tilted-ellipse system in lex order.

All six arms use exact integers and reduced rational coefficients; no `float` is used to determine an algebraic result. Go uses `math/big`, Node uses `BigInt`, and Python uses `int` and `Fraction`. The standalone C11 and Rust BigInt implementations use base-`2^64` limbs. The C arm uses the GCC/Clang 128-bit integer extension and a checked 4,096-bit ceiling; Rust keeps signed 64-bit values inline. The Alien arm exercises the public bounded API, including validation overhead; the other arms operate on the fixed trusted corpus. Integer primitives, container representations, and language-native optimization flags differ between arms. The modular checksum folds ordered canonical numerators, denominators, and delimiters modulo `2147483647`; the JSON SHA-256 hashes the three modular checksums, not the entire coefficient transcript. The separate [CAS oracle suite](../../tests/exp_cas_groebner_test.aln) pins exact basis coefficients to SymPy and hashes the full exact Sturm endpoints across native build modes and AArch64.
