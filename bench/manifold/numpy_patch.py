# The NumPy arm batches the same reductions over native binary64 panels.
# It uses exact pairwise distances, the same entropy search, and the same BH opening rule.
def squared(x, n, d):
    values = x.reshape(n, d)
    sq = np.zeros((n, n), dtype=np.float64)
    for j in range(d):
        delta = np.subtract.outer(values[:, j], values[:, j])
        sq += delta * delta
    return sq.reshape(-1)


def probabilities(sq, n, target):
    weights = np.zeros((n, n), dtype=np.float64)
    for i, row in enumerate(sq.reshape(n, n)):
        indexes = np.arange(n) != i
        delta = row[indexes] - np.min(row[indexes])
        gap = np.min(delta[delta > 0.0])
        lo, hi, beta = 0.0, 750.0, 375.0
        for _ in range(1201):
            energy = beta * delta / gap if beta <= 1.0 else beta * (delta / gap)
            good = energy <= 745.0
            u = np.zeros_like(energy)
            u[good] = np.exp(-energy[good])
            z = u.sum()
            h = log(z) + np.dot(energy[good], u[good]) / z
            if abs(h - target) < 5e-12:
                break
            if h > target:
                lo, beta = beta, 0.5 * (beta + hi)
            else:
                hi, beta = beta, 0.5 * (lo + beta)
        weights[i, indexes] = u / z
    return ((weights + weights.T) / (2 * n)).reshape(-1)


def kl_pairs(p, y, stats, n, plogp):
    dx = np.subtract.outer(y[::2], y[::2])
    dy = np.subtract.outer(y[1::2], y[1::2])
    den = 1.0 + (dx * dx + dy * dy)
    stats[0] = np.sum(1.0 / den) - n
    stats[1] = plogp + (np.dot(p, np.log(den).reshape(-1)) + log(stats[0]))


def attraction(p, y, g, n, iz, ex):
    dx = np.subtract.outer(y[::2], y[::2])
    dy = np.subtract.outer(y[1::2], y[1::2])
    q = 1.0 / (1.0 + (dx * dx + dy * dy))
    w = (4.0 * q) * (ex * p.reshape(n, n) - q * iz)
    g[::2], g[1::2] = np.sum(dx * w, axis=1), np.sum(dy * w, axis=1)


def bh_force(y, order, temp, node, info, used, row, rep, n):
    # Use the shared depth-limited tree builder, then visit each node over batches
    # of active query IDs. Each point still accumulates in depth-first child order.
    used[0] = 0
    order[:] = np.arange(n)
    root = tree(y, order, temp, node, info, used, 0, n, 32)
    x, v = y[::2], y[1::2]
    zs = np.zeros(n, dtype=np.float64)
    rxs, rys = rep[::2], rep[1::2]
    rep.fill(0.0)
    work = [(root, np.arange(n), np.ones(n, dtype=np.bool_))]
    while work:
        idx, ids, inside = work.pop()
        if idx < 0 or ids.size == 0:
            continue
        off, f = idx * 7, idx * 5
        lo, hi, kind = node[off:off+3]
        cx, cy, width, mx0, my0 = info[f:f+5]
        dx, dy = x[ids] - cx, v[ids] - cy
        sq = dx * dx + dy * dy
        if kind == 1:
            q = 1.0 / (1.0 + sq)
            massq = (hi - lo - inside.astype(np.int64)) * q
            zs[ids] += massq
            rxs[ids] += (dx * massq) * q
            rys[ids] += (dy * massq) * q
        elif kind == 2:
            accept = (~inside) & (width * width < 0.25 * sq)
            a, b = ids[accept], ids[~accept]
            q = 1.0 / (1.0 + sq[accept])
            massq = (hi - lo) * q
            zs[a] += massq
            rxs[a] += (dx[accept] * massq) * q
            rys[a] += (dy[accept] * massq) * q
            quad = (x[b] >= mx0).astype(np.int64) + 2 * (v[b] >= my0).astype(np.int64)
            below = inside[~accept]
            for child in range(3, -1, -1):
                ci = node[off + 3 + child]
                if ci >= 0:
                    work.append((ci, b, below & (quad == child)))
        else:
            for j in order[lo:hi]:
                a = ids[ids != j]
                dx, dy = x[a] - x[j], v[a] - v[j]
                q = 1.0 / (1.0 + (dx * dx + dy * dy))
                zs[a] += q
                rxs[a] += (dx * q) * q
                rys[a] += (dy * q) * q
    return float(zs.sum())


def householder(v, d, e, n):
    # The same lower-triangle Householder updates, expressed as packed panels.
    a = v.reshape(n, n)
    d[:] = a[-1]
    for i in range(n - 1, 0, -1):
        u = d[:i]
        scale = np.abs(u).sum()
        h = 0.0
        if scale == 0.0:
            e[i] = d[i - 1]
        else:
            u /= scale
            h = np.dot(u, u)
            f = u[-1]
            g = -sqrt(h) if f > 0.0 else sqrt(h)
            e[i] = scale * g
            h -= f * g
            u[-1] = f - g
            a[:i, i] = u
            lower = np.tril(a[:i, :i])
            z = (lower + np.tril(lower, -1).T) @ u / h
            z -= (np.dot(z, u) / (h + h)) * u
            a[:i, :i] -= np.tril(np.outer(u, z) + np.outer(z, u))
        u[:] = a[i - 1, :i]
        a[i, :i] = 0.0
        if scale == 0.0:
            a[:i, i] = 0.0
        d[i] = h
    for i in range(n - 1):
        a[-1, i] = a[i, i]
        a[i, i] = 1.0
        h = d[i + 1]
        if h != 0.0:
            u = a[:i + 1, i + 1]
            panel = a[:i + 1, :i + 1]
            panel -= np.outer(u / h, u @ panel)
        a[:i + 1, i + 1] = 0.0
    d[:] = a[-1]
    a[-1].fill(0.0)
    a[-1, -1] = 1.0
    e[0] = 0.0


def rotate_columns(v, n, i, c, s):
    a = v.reshape(n, n)
    old = a[:, i + 1].copy()
    a[:, i + 1] = s * a[:, i] + c * old
    a[:, i] = c * a[:, i] - s * old


def scale_stress(d, y, n):
    i, j = np.triu_indices(n, 1)
    delta = y.reshape(n, 2)[i] - y.reshape(n, 2)[j]
    sq = np.sum(delta * delta, axis=1)
    y *= np.dot(np.sqrt(sq), d[i * n + j]) / sq.sum()


def stress(d, y, n, out):
    i, j = np.triu_indices(n, 1)
    delta = y.reshape(n, 2)[i] - y.reshape(n, 2)[j]
    sq = np.sum(delta * delta, axis=1)
    error = np.sqrt(sq) - d[i * n + j]
    out[0] = np.dot(error, error)
    out[1] = sqrt(out[0] / sq.sum())


def majorize(d, y, z, n):
    dx = np.subtract.outer(y[::2], y[::2])
    dy = np.subtract.outer(y[1::2], y[1::2])
    dist = np.sqrt(dx * dx + dy * dy)
    weights = d.reshape(n, n)
    for k, delta in enumerate((dx, dy)):
        dxn = np.divide(delta, dist, out=np.zeros_like(delta), where=dist > 0.0)
        z[k::2] = (weights * dxn).sum(axis=1) * (1.0 / n)
