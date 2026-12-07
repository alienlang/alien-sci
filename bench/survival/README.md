# Survival analysis benchmark

Run from the checkout root after building `build/alien` and `build/alien-run`:

```sh
PATH="$PWD/build:$PATH" ./bench/survival/run.aln /tmp 0 3
```

Choose an available, idle CPU in place of `0`. `SURV_CC`, `SURV_SAN_CC`, `SURV_RUSTC`, `SURV_GO`, `SURV_NODE`, and `SURV_PYTHON` can select exact executables. Python needs NumPy. The C sanitizer compiler needs address, undefined-behavior, and leak sanitizer runtimes (`SURV_SAN_CC=clang` or an absolute path if GCC's runtimes are not installed). The runner rotates the arm order, records `uptime`, prints each raw timing in nanoseconds, and takes medians only after checking all three checksums in every arm. Node performs a complete untimed warmup first. Input generation and process startup are outside the timed kernels.

| Workload | Algorithms and timed work |
|---|---|
| 200,000 right-censored rows | Two stable bottom-up packed-index sorts, Kaplan-Meier with Greenwood variance and pointwise log-log intervals, then a two-group tied hypergeometric log-rank statistic and chi-square tail. |
| 50,000 rows × 12 covariates | Stable sort once, ten Efron Newton updates from zero, reverse risk-set moments with a running maximum shift, ridge 0.5 and a Cholesky solve per update. |
| 50,000 rows × 8 covariates | Log times, ten Weibull Newton updates, fitted negative location scores and Fenwick Harrell concordance. The intercept starts at the mean log time plus 0.4; `log(sigma)` starts at the log of the larger of the log-time population SD and 0.25. |

The fixed-update reference fits use well-scaled synthetic designs and no line search in any arm. They exercise the same likelihood, score, information, and tie kernels as the adaptive estimators, not their standardization, inference tables, or stopping policy. Design values are packed row-major. Fits accumulate only the lower triangle of their symmetric information matrix. The independent arms use local libm or NumPy ufuncs; implementations can batch equivalent moment operations. Every arm counts the distinct failure times and materializes the same packed curve table before reduction. A checksum rounds each workload's aggregate to eight decimal places. The pinned values are `463469151`, `77208561`, and `-531512108`.

Compiler flags are Alien `-O2 --strict-types`, C `-O3 -march=native -ffp-contract=fast`, Rust `-C opt-level=3 -C target-cpu=native`, and Go `GOAMD64=v3` with `CGO_ENABLED=0`. The benchmark does not change library capabilities; only the Alien benchmark entry point uses a clock.
