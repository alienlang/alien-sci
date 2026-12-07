"""Reproduce the correlated-box and regular EVT pins in exp_dist_copula_test.aln.

Optional reference only: NumPy and SciPy are not required by the Alien tests.
The normal boxes are independent conditional on a shared N(0,1) score. The
Student-t boxes add an independent chi-square radius. EVT pins are stationary
points refined from SciPy's fits, not values from its default stopping tolerance.
"""
from math import exp, inf, log, sqrt

import numpy as np
from scipy import integrate, optimize, special, stats


def boxes(n):
    rho, df = 0.42, 5.0
    lo = np.array([-1.5 + 0.07 * i for i in range(n)])
    hi = np.array([0.40 + 0.11 * i for i in range(n)])
    lo[0], hi[-1] = -inf, inf
    corr = rho * np.ones((n, n)) + (1 - rho) * np.eye(n)

    def normal(scale):
        def integrand(x):
            a = (lo * scale - sqrt(rho) * x) / sqrt(1 - rho)
            b = (hi * scale - sqrt(rho) * x) / sqrt(1 - rho)
            return np.prod(special.ndtr(b) - special.ndtr(a)) * stats.norm.pdf(x)

        return integrate.quad(integrand, -10, 10, epsabs=3e-13, epsrel=3e-13)[0]

    def t_integrand(log_radius):
        a = 0.5 * df
        radius = exp(log_radius)
        density = exp(a * log_radius - radius / 2 - special.gammaln(a) - a * log(2))
        return density * normal(sqrt(radius / df))

    t_ref = integrate.quad(t_integrand, -17, 6, epsabs=2e-11, epsrel=2e-11)[0]
    normal_scipy = stats.multivariate_normal.cdf(
        hi, cov=corr, lower_limit=lo, maxpts=2_000_000, rng=np.random.default_rng(123)
    )
    t_scipy = stats.multivariate_t.cdf(
        hi, shape=corr, df=df, lower_limit=lo, maxpts=2_000_000, random_state=np.random.default_rng(123)
    )
    print(f"{n}D normal {normal(1):.17g} scipy {normal_scipy:.17g}; t {t_ref:.17g} scipy {t_scipy:.17g}")


def evt(gev, xi):
    u = [((23 * i + 7) % 41 + 0.5) / 41 for i in range(41)]
    if gev:
        x = stats.genextreme(-xi, 1.2, 1.4).ppf(u)
        shape, loc, scale = stats.genextreme.fit(x)
        initial = [loc, log(scale), -shape]
    else:
        x = stats.genpareto(xi, 1.2, 1.4).ppf(u)
        shape, loc, scale = stats.genpareto.fit(x, floc=1.2)
        initial = [log(scale), shape]

    def loglik(v):
        m, ls, s = v if gev else (1.2, *v)
        z = (x - m) * np.exp(-ls)
        link = np.log1p(s * z)
        transformed = link / s
        return -len(x) * ls - np.sum(transformed + link + (np.exp(-transformed) if gev else 0))

    def gradient(v):
        # Complex-step differentiation is independent of the Alien analytic score formulas.
        return np.array([loglik(v + 1e-24j * e).imag / 1e-24 for e in np.eye(len(v))])

    fit = optimize.root(gradient, initial, tol=1e-11)
    assert np.linalg.norm(gradient(fit.x)) < 1e-9
    m, ls, s = fit.x if gev else (1.2, *fit.x)
    print(
        f"{'GEV' if gev else 'GPD'} xi={xi:g}: {m:.17g} {exp(ls):.17g} {s:.17g} {loglik(fit.x):.17g}; "
        f"SciPy default: {loc:.17g} {scale:.17g} {(-shape if gev else shape):.17g}"
    )


if __name__ == "__main__":
    for dim in (3, 5, 8):
        boxes(dim)
    for is_gev in (True, False):
        for shape in (-0.25, 0.0, 0.35):
            evt(is_gev, shape)
