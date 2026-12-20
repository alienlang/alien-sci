# Survival analysis benchmark

Run from the checkout root after building `build/alien` and `build/alien-run`:

```sh
PATH="$PWD/build:$PATH" ./bench/survival/run.aln /tmp 0 3
```

Choose an available, idle CPU in place of `0`. `SURV_CC`, `SURV_SAN_CC`, `SURV_RUSTC`, `SURV_GO`, `SURV_NODE`, and `SURV_PYTHON` can select exact executables. Python needs NumPy. The C sanitizer compiler needs address, undefined-behavior, and leak sanitizer runtimes (`SURV_SAN_CC=clang` or an absolute path if GCC's runtimes are not installed). The runner rotates the arm order, records `uptime`, prints each raw timing in nanoseconds, and takes medians only after checking all three checksums in every arm. Node performs a complete untimed warmup first. Input generation and process startup are outside the timed kernels.

- **200,000 right-censored rows:** Two stable bottom-up packed-index sorts, Kaplan-Meier with Greenwood variance and pointwise log-log intervals, then a two-group tied hypergeometric log-rank statistic and chi-square tail.
- **50,000 rows × 12 covariates:** Stable sort once, ten Efron Newton updates from zero, reverse risk-set moments with a running maximum shift, ridge 0.5 and a Cholesky solve per update.
- **50,000 rows × 8 covariates:** Log times, ten Weibull Newton updates, fitted negative location scores and Fenwick Harrell concordance. The intercept starts at the mean log time plus 0.4; `log(sigma)` starts at the log of the larger of the log-time population SD and 0.25.

The fixed-update reference fits use well-scaled synthetic designs and no line search in any arm. They exercise the same likelihood, score, information, and tie kernels as the adaptive estimators, not their standardization, inference tables, or stopping policy. Design values are packed row-major. Fits accumulate only the lower triangle of their symmetric information matrix. The independent arms use local libm or NumPy ufuncs; implementations can batch equivalent moment operations. Every arm counts the distinct failure times and materializes the same packed curve table before reduction. A checksum rounds each workload's aggregate to eight decimal places. The pinned values are `463469151`, `77208561`, and `-531512108`.

Compiler flags are Alien `-O2 --strict-types`, C `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3` with `CGO_ENABLED=0`. The benchmark does not change library capabilities; only the Alien benchmark entry point uses a clock.

## Latest Verified Results (`results.json`, CPU 52, 7 Rounds, GCC 15.2.1, Rust 1.99.1, Go 1.27.3, Node v24.19.0, Python 3.12.15 / NumPy 2.5.5, Clang 21.1.0 C ASan+UBSan+LSan PASS)

All 18 arms `med/min <= 1.093` (max Alien `1.029`), exact 6-language checksum parity (`463469151`, `77208561`, `-531512108`), `4.68x` equal-suite geomean vs best native (`3/3 #1` clean sweep):

- **`km_logrank` (`#1` overall):** Alien **5.24 ms** (**11.71x** vs Rust `61.36 ms`, **12.17x** C `63.79 ms`, **12.41x** Go `65.05 ms`, **21.13x** Node `110.77 ms`, **735.31x** Python/NumPy `3,853.94 ms`).
- **`cox_efron` (`#1` overall):** Alien **30.94 ms** (**3.01x** vs C `93.07 ms`, **3.82x** Rust `118.10 ms`, **5.38x** Go `166.47 ms`, **7.56x** Node `233.89 ms`, **179.60x** Python/NumPy `5,556.56 ms`).
- **`weibull_aft_cindex` (`#1` overall):** Alien **15.45 ms** (**2.90x** vs C `44.82 ms`, **3.71x** Rust `57.35 ms`, **7.76x** Go `119.90 ms`, **9.00x** Node `139.01 ms`, **70.63x** Python/NumPy `1,090.99 ms`).
