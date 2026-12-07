"""Independent references for the deterministic time-series fixtures."""
import math

import numpy as np
from scipy import linalg, optimize, special
from statsmodels.stats.diagnostic import acorr_ljungbox
from statsmodels.tsa.api import VAR
from statsmodels.tsa.arima.model import ARIMA
from statsmodels.tsa.statespace.sarimax import SARIMAX
from statsmodels.tsa.stattools import acf, adfuller, pacf_yw


Y = np.array([0.2, -0.4, 0.7, 1.1, -0.2, 0.5, 0.8, -0.3, -0.9, 0.0, 0.1, -0.7, 0.8, 0.2, -0.5, 0.3])


def normal(seed):
    """Twelve centered uniforms, for reproducible synthetic input, not simulation quality."""
    while True:
        total = -6.0
        for _ in range(12):
            seed = (seed * 48271) % 2147483647
            total += seed / 2147483647.0
        yield total


def arma_series(n):
    """Burn in an ARMA(2,1) with an AR pair well separated from the MA zero."""
    z = normal(200)
    prev = older = e0 = 0.0
    out = []
    for i in range(n + 100):
        e = next(z)
        new = ((0.65 * prev - 0.28 * older) + (e + 0.35 * e0))
        if i >= 100:
            out.append(new)
        older, prev, e0 = prev, new, e
    return np.array(out)


def var_series(n):
    """A causal first-to-second predictor; the third equation has independent innovations."""
    z = normal(9821)
    prev = np.zeros(3)
    older = np.zeros(3)
    out = []
    for i in range(n + 100):
        e = list(next(z) for _ in range(3))
        new = np.array([(0.4 * prev[0] - 0.2 * older[0]) + e[0],
                        (0.65 * prev[0] + 0.35 * prev[1]) + (0.2 * older[0] + e[1]),
                        (0.4 * prev[2] - 0.15 * older[2]) + e[2]])
        if i >= 100:
            out.append(new)
        older, prev = prev, new
    return np.array(out)


def garch_series(n):
    """Plant a persistent Gaussian GARCH(1,1)."""
    z = normal(7583)
    h = 1.0
    out = []
    for i in range(n + 100):
        e = math.sqrt(h) * next(z)
        h = 0.08 + 0.12 * (e * e) + 0.8 * h
        if i >= 100:
            out.append(e)
    return np.array(out)


def gjr_series(n):
    """Variance-standardized t_8 innovations, using the same deterministic normals as the Alien fixture."""
    z = normal(39581)
    h = 1.0
    out = []
    for i in range(n + 100):
        a = next(z)
        s = 0.0
        for _ in range(8):
            x = next(z)
            s += x * x
        e = math.sqrt(h) * (a * math.sqrt(6.0 / s))
        v = e * e
        h = ((0.08 + 0.10 * v) + 0.12 * (v if e < 0.0 else 0.0)) + 0.78 * h
        if i >= 100:
            out.append(e)
    return np.array(out)


def garch_loss(y, z, back):
    """Direct, independent GARCH/GJR log-density and analytic score (p=q=1)."""
    student = len(z) == 5
    if student:
        omega, alpha, gamma, beta, nu = z
        df = nu - 2
        norm = special.gammaln((nu + 1) / 2) - special.gammaln(nu / 2) - math.log(df * math.pi) / 2
        dn = (special.digamma((nu + 1) / 2) - special.digamma(nu / 2) - 1 / df) / 2
    else:
        omega, alpha, beta = z
        gamma = 0.0
        norm = -math.log(2 * math.pi) / 2
    e2 = back
    ng = back / 2
    h = back
    dh = np.zeros(len(z))
    score = []
    ll = []
    for e in y:
        dh = (np.array([1., e2, ng, h, 0.] if student else [1., e2, h]) + beta * dh)
        h = omega + alpha * e2 + gamma * ng + beta * h
        e2 = e * e
        ng = e2 if e < 0 else 0.0
        s = e2 / h
        if student:
            lg = math.log1p(s / df)
            fac = (nu + 1) * s / (df + s)
            ll.append(norm - (math.log(h) + (nu + 1) * lg) / 2)
            row = (fac - 1) / (2 * h) * dh
            row[-1] = dn + (fac / df - lg) / 2
        else:
            ll.append(norm - (math.log(h) + s) / 2)
            row = (s - 1) / (2 * h) * dh
        score.append(row)
    return math.fsum(ll), np.array(score), h


def arma_oracle(y, ar, ma, d=0):
    """Two unrelated routes: joint Toeplitz density and statsmodels' stationary Kalman filter."""
    x = np.diff(y, n=d)
    r = max(len(ar), len(ma) + 1)
    t = np.eye(r, k=1)
    t[: len(ar), 0] = ar
    shock = np.zeros(r)
    shock[: len(ma) + 1] = [1., *ma]
    p = linalg.solve_discrete_lyapunov(t, np.outer(shock, shock))
    col = []
    for _ in x:
        col.append(p[0, 0])
        p = t @ p
    cov = linalg.toeplitz(col) * 0.7
    ll = -0.5 * (len(x) * math.log(2 * math.pi) + np.linalg.slogdet(cov)[1] + x @ np.linalg.solve(cov, x))
    model = SARIMAX(y, order=(len(ar), d, len(ma)), trend='n', simple_differencing=True)
    model.ssm.tolerance = 0  # Do not truncate the transient covariance recursion.
    ref = model.filter([*ar, *ma, 0.7])
    arima = ARIMA(x, order=(len(ar), 0, len(ma)), trend='n')
    arima.ssm.tolerance = 0
    arima_ll = arima.filter([*ar, *ma, 0.7]).llf
    np.testing.assert_allclose(ll, [ref.llf, arima_ll], atol=1e-12, rtol=0)
    return ll, ref.get_forecast(3).predicted_mean, ref.get_forecast(3).var_pred_mean


def show():
    np.set_printoptions(precision=17)
    for ar, ma, d in [([.48, -.31], [], 0), ([], [.24, -.35], 0), ([.51, -.27], [.32], 0), ([.45], [.3], 1)]:
        print('ARMA', ar, ma, d, *arma_oracle(Y, ar, ma, d))
    print('ACF', acf(Y, nlags=4, fft=False))
    print('PACF', pacf_yw(Y, nlags=4, method='mle'))
    print('LJUNG', acorr_ljungbox(Y, lags=[4], model_df=1).values)
    for trend in ('n','c','ct','ctt'):
        print('ADF',trend, adfuller(Y, maxlag=2, regression=trend, autolag=None)[:2])
    for z in ([.08,.12,.8],[.07,.16,-.04,.76,7.7]):
        ll, s, h = garch_loss(Y, z, 0.6)
        print('GARCH',z,ll,s.sum(axis=0),h)
    y = garch_series(1000)
    weights = .94 ** np.arange(75)
    bc = weights @ (y[:75] ** 2) / weights.sum()
    def loss(z):
        ll, scores, _ = garch_loss(y, z, bc)
        return -ll, -scores.sum(axis=0)
    fit = optimize.minimize(loss, [.08,.12,.8], method='BFGS', jac=True)
    z = fit.x
    step = 5e-6
    w = np.eye(3) * step
    h = np.array([(loss(z+d)[1]-loss(z-d)[1])/(2*step) for d in w])
    lin = np.linalg.solve(h, garch_loss(y,z,bc)[1].T)
    print('GARCH fit', bc, z, -fit.fun, np.sqrt((lin*lin).sum(axis=1)))
    try:
        from arch import arch_model
    except ImportError:
        print('[SKIP] Student GJR fit: arch not importable')
    else:
        fit = arch_model(gjr_series(1000), mean='Zero', p=1, o=1, q=1, dist='t').fit(disp='off', tol=1e-11)
        assert fit.convergence_flag == 0
        print('GJR fit', fit.loglikelihood, fit.params.values, fit.std_err.values)
    for n in (500,):
        z = VAR(var_series(n)).fit(2)
        print('VAR coef', z.params.ravel())
        print('VAR cov', z.sigma_u.ravel())
        print('VAR ic',z.aic,z.bic,z.hqic, max(abs(1/z.roots)))
        print('VAR first irfs', z.irf(3).orth_irfs[:2].ravel())
        print('VAR last forecast', z.forecast(z.endog[-2:],3)[-1])
        print('VAR select',VAR(var_series(n)).select_order(5).selected_orders)
        for i in (0,2):
            print('VAR granger',i,z.test_causality(1,[i]).test_statistic,z.test_causality(1,[i]).pvalue)


if __name__ == '__main__':
    show()
