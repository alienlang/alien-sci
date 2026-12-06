"""Independent NumPy reference: vectorized UKF/PF and COO-reduced PCG graph solve."""
import sys

import numpy as np


def motion(x):
    a, b, u, v, p, q = x.T
    return np.stack((a + (0.1*u + 0.005*p), b + (0.1*v + 0.005*q), 0.99*u + 0.1*p,
                     0.99*v + 0.1*q, 0.98*p + 0.002*np.sin(0.1*b), 0.98*q - 0.002*np.sin(0.1*a)), axis=-1)


def observe(x):
    a, b = x[..., :2].T
    return np.stack((a + 0.03*(b*b), b + 0.015*np.sin(a)), axis=-1)


C = 0.7**2 * 6
W = np.full(13, 0.5/C)
W[0] = 1 - 6/C + (1 - 0.7**2 + 2)


def points(x, p):
    l = np.sqrt(C) * np.linalg.cholesky(p).T
    out = np.empty((13, 6))
    out[0], out[1::2], out[2::2] = x, x + l, x - l
    return out


def moments(y, noise):
    diff = y[1:] - y[0]
    mu = y[0] + np.sum(0.5/C * (diff[0::2] + diff[1::2]), axis=0)
    err = y - mu
    return mu, (err.T * W) @ err + noise, err


def ukf():
    x, truth = np.array([.1, -.1, .7, .5, 0, 0]), np.array([.2, -.3, .8, .6, .04, -.03])
    p, q, r = np.eye(6)*.08, np.eye(6)*.0004, np.eye(2)*.0064
    for i in range(500):
        truth = motion(truth)
        z = observe(truth) + [.03*np.sin(.17*i), .025*np.cos(.17*i)]
        x, p, _ = moments(motion(points(x, p)), q)
        a = points(x, p)
        obs, cov, err = moments(observe(a), r)
        c = ((a-x).T * W) @ err
        k = np.linalg.solve(cov, c.T).T
        x += k @ (z - obs)
        p -= k @ c.T
    return np.r_[x, p.diagonal()]


def pf():
    n, seed = 2000, 8391
    j = np.arange(n)
    x = .01*np.stack((j % 50 - 25, j // 50 - 20), axis=1)
    anchors = np.array([[-1., -2.], [9., 2.]])

    def uniform(count):
        nonlocal seed
        for _ in range(count):
            seed = (1664525*seed + 1013904223) & 0xffffffff
            yield seed/4294967296.

    for i in range(1, 201):
        t = np.array([.036*i, -.021*i]) - anchors
        z = np.sqrt(np.sum(t*t, axis=1)) + [.025*np.sin(i*.13), .025*np.cos(i*.17)]
        u = np.fromiter(uniform(n), dtype=np.float64, count=n) - .5
        x[:, 0] += .036 + .08*u
        x[:, 1] += -.021 + .06*np.sin(7*u)
        v = x[:, None, :] - anchors
        d = np.sqrt(np.sum(v*v, axis=2)) - z
        w = -50*np.sum(d*d, axis=1)
        w = np.exp(w - np.max(w))
        c = np.cumsum(w)
        if i < 200:
            x = x[np.searchsorted(c, (j+next(uniform(1)))/n*c[-1], side='right')]
    w /= c[-1]
    mu = w @ x
    delta = x - mu
    return np.r_[mu, ((delta.T*w) @ delta).ravel(), 1/(w @ w)]


PI = np.pi


def wrap(x):
    return np.where(x > PI, x - 2*PI, np.where(x <= -PI, x + 2*PI, x))


def relative(a, b):
    x, y, d = (b-a).T
    c, s = np.cos(a[:, 2]), np.sin(a[:, 2])
    return c*x+s*y, c*y-s*x, wrap(d)


def perturb(p, i, n):
    shift = np.stack((n*np.sin(.73*i), n*np.cos(1.13*i), .4*n*np.sin(.29*i)), axis=1)
    v = p + shift
    v[:, 2] = wrap(v[:, 2])
    return v


def linearize(x, a, b, z, deriv):
    p, q = x.reshape(-1, 3)[a], x.reshape(-1, 3)[b]
    ux, uy, theta = relative(p, q)
    c, s = np.cos(z[:, 2]), np.sin(z[:, 2])
    u, v = ux-z[:, 0], uy-z[:, 1]
    t, k = c*u+s*v, c*v-s*u
    d = wrap(theta-z[:, 2]); h = .5*d; d2 = d*d
    small = np.abs(d) < .01
    ss = np.sin(np.where(small, 1., h))
    cot = np.cos(h)/ss
    g = np.where(small, 1-d2*(1/12+d2*(1/720+d2/30240)), h*cot)
    e = np.stack((g*t+h*k, g*k-h*t, d), axis=1)
    weight = np.array([4., 4., 16.])
    cost = np.sum(weight*e**2)
    if not deriv:
        return cost
    dg = np.where(small, -d*(1/6+d2*(1/180+d2/5040)), .5*(cot-h/(ss*ss)))
    cp, sp = np.cos(p[:, 2]+z[:, 2]), np.sin(p[:, 2]+z[:, 2])
    j, l = g*cp-h*sp, g*sp+h*cp
    rx, ry, tx, ty = dg*t+.5*k, dg*k-.5*t, c*uy-s*ux, -c*ux-s*uy
    jac = np.zeros((len(a), 3, 6))
    jac[:, 0, :] = np.stack((-j, -l, g*tx+h*ty-rx, j, l, rx), axis=1)
    jac[:, 1, :] = np.stack((l, -j, g*ty-h*tx-ry, -l, j, ry), axis=1)
    jac[:, 2, 2], jac[:, 2, 5] = -1., 1.
    weighted = jac.transpose(0, 2, 1) * weight
    return cost, weighted @ jac, -(weighted @ e[..., None])[:, :, 0]


def pcg(data, rows, cols, b, d, lam):
    r = b.copy()
    inverse = 1 / ((1+lam)*np.r_[np.ones(3), d[3:]])
    p = r * inverse
    x = np.zeros_like(b)
    rz = r @ p
    tol = 1e-24*(b @ b)
    for _ in range(2048):
        if rz <= 0:
            break
        q = np.bincount(rows, data*p[cols], minlength=len(b)) + lam*d*p
        a = rz / (p @ q)
        x += a*p
        r -= a*q
        if r @ r <= tol:
            break
        z = r * inverse
        rznew = r @ z
        p = z + (rznew/rz)*p
        rz = rznew
    return x


def graph():
    n, ne = 256, 400
    a = np.arange(ne) % n
    b = (a + np.where(np.arange(ne) < n, 1, n//4)) % n
    t = 2*PI*(np.arange(n)/n)
    truth = np.stack((6*np.cos(t), 6*np.sin(t), wrap(t+PI/2)), axis=1)
    guess = perturb(truth, np.arange(n), .55)
    guess[0] = truth[0]
    x = guess.ravel()
    z = perturb(np.stack(relative(truth[a], truth[b]), axis=1), np.arange(1, ne+1), .005)
    ids = np.concatenate((3*a[:, None]+np.arange(3), 3*b[:, None]+np.arange(3)), axis=1)
    rr = np.repeat(ids, 6, axis=1).ravel()
    cc = np.tile(ids, (1, 6)).ravel()
    active = (rr >= 3) & (cc >= 3)
    keys, inverse = np.unique(rr[active]*len(x)+cc[active], return_inverse=True)
    rows, cols = np.divmod(keys, len(x))
    is_diag = rows == cols
    lam = 1e-5
    cost = linearize(x, a, b, z, False)
    for _ in range(10):
        _, h, r = linearize(x, a, b, z, True)
        data = np.bincount(inverse, h.ravel()[active])
        d = np.bincount(rows[is_diag], data[is_diag], minlength=len(x))
        rhs = np.bincount(ids.ravel(), r.ravel(), minlength=len(x))
        rhs[:3] = 0.
        proposal = x + pcg(data, rows, cols, rhs, d, lam)
        proposal[2::3] = wrap(proposal[2::3])
        c = linearize(proposal, a, b, z, False)
        if c < cost:
            x, cost, lam = proposal, c, lam*.25
        else:
            lam *= 8
    return np.r_[cost, x]


if __name__ == '__main__':
    out = {'ukf': ukf, 'pf': pf, 'graph': graph}[sys.argv[1]]()*100000.0
    print('CHECK', *np.trunc(out + np.copysign(.5, out)).astype(np.int64))
