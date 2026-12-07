"""Generate independent SciPy/HiGHS MILP objective and status assertions for Alien."""

import sys

try:
    import numpy as np
    from scipy.optimize import Bounds, LinearConstraint, milp
except ImportError:
    print("[SKIP] MILP HiGHS oracle: NumPy and scipy.optimize.milp not found", file=sys.stderr)
    sys.exit(77)


SEED = 19387


def cases():
    """Yield source matrices, exact senses, and ordered bounds from a fixed corpus."""
    rng = np.random.default_rng(SEED)
    for i in range(12):
        p, h = 5 + i % 5, 1 + i % 3
        a = rng.integers(1, 9, (h, p))
        yield (f"binary-knapsack-{i}", a, np.floor(a.sum(axis=1) * 0.45),
               -np.arange(2, p + 2) - rng.integers(0, 9, p), [-1] * h,
               [0] * p, [1] * p, [1] * p)
    for i in range(8):
        p, h = 7 + i % 4, 4 + i % 3
        a = rng.integers(0, 2, (h, p))
        a[:, 0] = 1
        yield (f"set-cover-{i}", a, [1] * h, rng.integers(1, 15, p), [1] * h,
               [0] * p, [1] * p, [1] * p)
    for i in range(9):
        p, h = 3 + i % 3, 2 + i % 2
        a = rng.integers(-4, 5, (h, p))
        anchor = rng.integers(-1, 3, p)
        yield (f"general-integer-{i}", a, a @ anchor + np.array([0] + [2] * (h - 1)),
               rng.integers(-9, 8, p), [0] + [-1] * (h - 1), [-2] * p, [4] * p, [1] * p)
    for i in range(9):
        # The coefficients are dyadic but branching still mixes integer and continuous variables.
        a = [[2, 1, 0], [0, 1, 1], [1, 0, -1]]
        yield (f"mixed-or-lp-{i}", a, [3.25 + i * 0.125, 2.5, -1.5], [-4, -2, -1], [-1, 0, 1],
               [0, 0, 0], [3, 2.5, 2.5], [i % 2, 0, 0])
    for i in range(5):
        f, m = 2 + i % 2, 3 + i % 3
        p = f + f * m
        a = np.zeros((m + f + f * m, p))
        demand = rng.integers(1, 4, m)
        for j in range(f):
            for k in range(m):
                col = f + j * m + k
                a[k, col] = 1
                a[m + j, col] = demand[k]
                a[m + f + j * m + k, [j, col]] = [-1, 1]
            a[m + j, j] = -max(demand.max(), (demand.sum() + 1) // 2)
        yield (f"facility-{i}", a, [1] * m + [0] * (f + f * m), rng.integers(1, 12, p),
               [0] * m + [-1] * (f + f * m), [0] * p, [1] * p, [1] * f + [0] * (f * m))
    for i in range(4):
        # Real feasibility and integer infeasibility, including an unbounded continuous objective.
        yield (f"integer-infeasible-{i}", [[2, 2, 0]], [1 + 2 * i], [0, 0, -1], [0],
               [0, 0, 0], [5, 5, np.inf if i % 2 else 1], [1, 1, 0])
    for i in range(4):
        yield (f"unbounded-{i}", [[0, 1]], [i + 1], [-1, 0], [-1],
               [0 if i % 2 else -np.inf, 0], [np.inf, 1], [i % 2, 0])


def alien_f64(x):
    return repr(float(x))


def vec(kind, values, encode):
    encoded = "".join(" " + encode(x) for x in values)
    if kind == "vec":
        return "(vec" + encoded + ")"
    return "(" + kind + "-from-list (list" + encoded + "))"


def as_alien(case):
    name, a, b, c, senses, lo, hi, flags = case
    a, b, c = np.array(a, dtype=float), np.array(b, dtype=float), np.array(c, dtype=float)
    senses = np.array(senses)
    low = np.where(senses == -1, -np.inf, b)
    high = np.where(senses == 1, np.inf, b)
    ans = milp(c, integrality=flags, bounds=Bounds(lo, hi), constraints=LinearConstraint(a, low, high),
               options={"mip_rel_gap": 0.0})
    if ans.status == 4:
        ans = milp(c, integrality=flags, bounds=Bounds(lo, hi), constraints=LinearConstraint(a, low, high),
                   options={"mip_rel_gap": 0.0, "presolve": False})
    if ans.status not in (0, 2, 3):
        raise RuntimeError(f"{name}: HiGHS did not certify a reference status: {ans.message}")
    model = "(m/milp-model " + " ".join((vec("f64-vec", a.flat, alien_f64), vec("f64-vec", b, alien_f64),
             vec("f64-vec", c, alien_f64), vec("i32-vec", senses, str),
             vec("vec", lo, lambda x: alien_f64(x) if np.isfinite(x) else "nil"),
             vec("vec", hi, lambda x: alien_f64(x) if np.isfinite(x) else "nil"), vec("u8-vec", flags, str))) + ")"
    value = alien_f64(ans.fun) if ans.status == 0 else "0.0"
    return f'  (check "{name}" {model} {ans.status} {value})'


def gmi_cases():
    """Each odd RHS induces a dyadic fractional basic integer and a certified cut."""
    for i, k in enumerate((2, 4, 8, 16, 32, 64)):
        a = np.array([[k, 1.0], [1.0, 0.0], [0.0, 1.0]])
        b = np.array([k + k / 2, 3.0, 1.0])
        c = np.array([-1.0, 0.0])
        integrality = [1, i % 2]
        ans = milp(c, integrality=integrality, bounds=Bounds(0, np.inf),
                   constraints=LinearConstraint(a, -np.inf, b), options={"mip_rel_gap": 0.0})
        if ans.status != 0:
            raise RuntimeError("expected a finite GMI witness")
        fields = (vec("f64-vec", a.flat, alien_f64), vec("f64-vec", b, alien_f64),
                  vec("f64-vec", c, alien_f64), vec("u8-vec", integrality, str),
                  vec("f64-vec", ans.x, alien_f64))
        yield "  (check-gmi " + " ".join(fields) + ")"


def main():
    terms = [as_alien(case) for case in cases()]
    cuts = list(gmi_cases())
    print(''';;; Generated from independently solved SciPy/HiGHS cases.
(import exp.milp :as m)
(import exp.milp_simplex :as lp)
(import exp.stats_num :as n)
(import exp.milp_cut :as cut)
(import result :as r)

;; Each case checks the objective independently and checks the returned source-space certificate.
(def- check ((name str) (model (r/Result m/MilpModel str)) (status i64) (value f64)) -> str
  (match model
    ((r/Err e) (error (cat name " model: " e)))
    ((r/Ok p)
     (match (m/milp-solve-model p (m/default-milp-limits))
       ((r/Err e) (error (cat name " solve: " e)))
       ((r/Ok answer)
        (match answer
          ((m/Optimal v x lb nodes cuts)
           (if (and (fx= status 0) (f64< (n/abs (f64- v value)) 1e-9) (lp/primal-feasible? p x t)
                    (not (f64> lb v)) (not (f64> (f64- v lb) (f64* 1e-9 (n/max-f 1.0 (n/abs v))))))
             (cat name ":" (str v) ":" (str nodes) ":" (str cuts))
             (error (cat name " unexpected optimum " (str v) ", reference " (str value)))))
          ((m/Infeasible _) (if (fx= status 2) (cat name ":infeasible") (error (cat name " unexpected infeasible"))))
          ((m/Unbounded _) (if (fx= status 3) (cat name ":unbounded") (error (cat name " unexpected unbounded"))))
          ((m/NodeLimit _ _ _ _) (error (cat name " node limit")))))))))

  ;; Compares the generated GMI halfspace to the independently solved integer optimum.
(def- check-gmi ((a f64-vec) (b f64-vec) (c f64-vec) (flags u8-vec) (oracle f64-vec)) -> str
  (let ((limits (m/default-milp-limits)))
    (match (lp/lp-solve-standard a b c limits nil)
      ((r/Err e) (error e))
      ((r/Ok result)
       (match result
         ((lp/LpOptimal x _ _ _ _ hint)
          (match (cut/milp-gmi-cut a b flags x hint limits)
            ((r/Err e) (error e))
            ((r/Ok maybe)
             (match maybe
               ((r/None) (error "expected a violated dyadic GMI cut"))
               ((r/Some result)
                (match result
                  ((cut/Gmi row rhs)
                   (if (and (f64> (f64- (f64-vec-dot row x) rhs) 1e-9)
                            (not (f64> (f64- (f64-vec-dot row oracle) rhs) 1e-9)))
                     "GMI" (error "cut failed independent HiGHS witness")))))))))
         (_ (error "expected a bounded GMI relaxation")))))))

;; Emit one deterministic objective/status/counter transcript after every reference check passes.
(def main () -> str
  (cat''')
    print('\n  " "\n'.join(terms + cuts))
    print(f'  " MILP_HIGHS_OK CASES={len(terms)} GMI={len(cuts)} ALL_TESTS_PASSED"))')


if __name__ == "__main__":
    main()
