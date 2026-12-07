"""Optional independent reference for the SSM oracle fixtures (NumPy, SciPy, statsmodels)."""
import numpy as np
from scipy.linalg import cholesky, cho_solve
from scipy.optimize import minimize, root
from statsmodels.tsa.statespace.mlemodel import MLEModel
from statsmodels.tsa.statespace.structural import UnobservedComponents


def normal_stream(seed):
    """Yield fixture draws using the same explicit, portable integer recurrence."""
    while True:
        z = 0.0
        for _ in range(12):
            seed = (seed * 1664525 + 1013904223) % (2**32)
            z += seed / 2**32
        yield z - 6.0


def generate(n, truth=(0.3, 0.7), slope=None, seed=7171):
    """Exact fixture generator mirrored in the pure Alien test."""
    x = trend = 0.0
    q, r = truth

    draws = normal_stream(seed)
    y = np.empty(n)
    for i in range(n):
        y[i] = x + r**0.5 * next(draws)
        x += trend + q**0.5 * next(draws)
        if slope is not None:
            trend += slope**0.5 * next(draws)
    return y


def contrast_fit(y, order):
    """Eliminate the diffuse directions with unit-Jacobian first/second differences."""
    diff = np.diff(np.eye(y.size), axis=0, n=order)
    z = diff @ y
    first = np.diff(np.eye(z.size + 1), axis=0)
    eye = np.eye(z.size)
    basis = np.array([eye, diff @ diff.T] if order == 1 else [first @ first.T, eye, diff @ diff.T])
    start = [0.3, 0.7] if order == 1 else [0.3, 0.05, 0.7]
    return optimize_contrast(z, basis, y.size, start)


def optimize_contrast(z, basis, nobs, start):
    eye = np.eye(z.size)

    def score(w):
        c = np.einsum('i,ijk->jk', w, basis)
        l = cholesky(c, lower=True)
        x = cho_solve((l, True), z)
        grad = np.einsum('ij,kji->k', cho_solve((l, True), eye) - np.outer(x, x), basis)
        return 0.5 * (nobs * np.log(2 * np.pi) + 2 * np.log(l.diagonal()).sum() + z @ x), 0.5 * grad

    fit = minimize(score, start, jac=True, method='L-BFGS-B', bounds=[(0, None)] * len(start),
                   options={'ftol': 1e-15, 'gtol': 1e-11, 'maxiter': 1000, 'maxls': 50})
    polished = root(lambda w: score(w)[1], fit.x, tol=1e-12)
    assert fit.success and np.max(np.abs(score(polished.x)[1])) < 1e-9
    return -score(polished.x)[0], polished.x


def factor_reference():
    """Eliminate x0 using y[0,0] as the anchor, giving a proper contrast Gaussian."""
    n, phi, h = 64, 0.625, np.array([1.0, 0.5])
    draws, x, y = normal_stream(90909), 0.0, np.empty((n, 2))
    for i in range(n):
        y[i, 0] = x + 0.375**0.5 * next(draws)
        y[i, 1] = 0.5 * x + 0.375**0.5 * next(draws)
        x = phi * x + 0.5 * next(draws)
    load = np.outer(phi**np.arange(n), h).ravel()
    contrast = np.eye(2 * n)[1:]
    contrast[:, 0] = -load[1:]
    process = np.zeros((2 * n, n - 1))
    for i in range(1, n):
        process[2 * i : 2 * i + 2, :i] = np.outer(h, phi**np.arange(i - 1, -1, -1))
    a = contrast @ process
    basis = np.array([a @ a.T, contrast @ contrast.T])
    ll, var = optimize_contrast(contrast @ y.ravel(), basis, 2 * n, [0.25, 0.375])
    m = MLEModel(y, k_states=1, k_posdef=1, initialization='diffuse')
    m.ssm.tolerance = 0
    m.ssm['design'] = h[:, None]
    m.ssm['transition'] = np.array([[phi]])
    m.ssm['selection'] = np.eye(1)
    m.ssm['state_cov'] = var[:1].reshape(1, 1)
    m.ssm['obs_cov'] = var[1] * np.eye(2)
    assert abs(m.ssm.loglike() - ll) < 1e-10
    print('fixed-loading factor block Gaussian L-BFGS-B + score root:', ll, [format(x, '.17g') for x in var])


def main():
    y = np.array([0.75, 0.9, 1.25, 1.4, 1.9, 1.6, 1.85, 2.1])
    for order, kind, parameters in [(1, 'local level', [0.7, 0.3]), (2, 'local linear trend', [0.7, 0.3, 0.06])]:
        model = UnobservedComponents(y, level=kind, use_exact_diffuse=True)
        out = model.smooth(parameters)
        print(kind, 'statsmodels fixed likelihood', model.loglike(parameters), 'states', out.filtered_state.T.ravel().tolist())
        series = generate(96, slope=0.05 if order == 2 else None)
        ll, var = contrast_fit(series, order)
        oracle = UnobservedComponents(series, level=kind, use_exact_diffuse=True)
        # Evaluate every prediction instead of the library's early steady-state shortcut.
        oracle.ssm.tolerance = 0
        assert abs(oracle.loglike(np.roll(var, 1)) - ll) < 1e-10
        print(kind, 'block Gaussian L-BFGS-B + score root:', ll, [format(x, '.17g') for x in var])
    factor_reference()


if __name__ == '__main__':
    main()
