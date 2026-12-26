;; .alien-repo.sexp -- Declarative repository gate configuration for alienlang/alien-sci.
;; Narrowly allowlists existing multi-language benchmark reference baselines matching
;; bench/<suite>/*.{c,h,go,js,cjs,mjs,py,rs} (one directory level under bench/) and
;; the 4 exact Python numerical reference oracles under tests/data/*_reference.py.
;; All library, test, and harness source code remains Pure Alien (.aln / .als).
(alien-repo
  (allow-non-aln
    "bench/*/*.c"
    "bench/*/*.h"
    "bench/*/*.go"
    "bench/*/*.js"
    "bench/*/*.cjs"
    "bench/*/*.mjs"
    "bench/*/*.py"
    "bench/*/*.rs"
    "tests/data/dist_copula_reference.py"
    "tests/data/geodesy_reference.py"
    "tests/data/milp_reference.py"
    "tests/data/tsa_reference.py"))
