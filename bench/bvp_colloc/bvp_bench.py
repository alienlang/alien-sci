"""Exact apples-to-apples Python/NumPy baseline for the six-language BVP collocation benchmark."""
import math
import sys
import time
import numpy as np

PI_VAL = 3.141592653589793
FD_EPS = 1.4901161193847656e-8
LOB_T1 = 0.17267316464601143
LOB_T3 = 0.8273268353539886


def digest_vec(v):
    h = 2166136261
    for val in v:
        x = float(val) * 1.0e5
        q = int(x - 0.5) if x < 0.0 else int(x + 0.5)
        u = q & 0xFFFFFFFF
        for _ in range(4):
            h = ((h ^ (u & 0xFF)) * 16777619) & 0xFFFFFFFF
            u >>= 8
    return h


def fill_rand(n, s):
    out = np.empty(n, dtype=np.float64)
    for i in range(n):
        s = (s * 1664525 + 1013904223) % 2147483648
        out[i] = (s % 20001) / 10000.0 - 1.0
    return out, s


def pow2_inv_vec(arr):
    if np.any(~(arr > 0.0)) or np.any(~np.isfinite(arr)):
        return None
    _, exps = np.frexp(arr)
    e = np.clip(1 - exps, -1020, 1020)
    return np.ldexp(np.ones_like(arr), e)


def abd_factor(a, b, c, ga, gb, gp, m, n, k):
    nk = n + k
    rp = n + nk
    cp = n + rp
    m1 = m - 1
    nvars = (m + 1) * n + k
    u_rows = 0 if m == 1 else (m1 * n + rp)
    u = np.zeros((u_rows, cp), dtype=np.float64)
    l = np.zeros((m1 * n, nk), dtype=np.float64)
    fin = np.zeros((rp, rp), dtype=np.float64)
    piv = np.zeros(m1 * n + rp, dtype=np.int64)
    rs = np.zeros(rp, dtype=np.float64)

    ga_r = ga.reshape(nk, n)
    gb_r = gb.reshape(nk, n)
    gp_r = gp.reshape(nk, k) if k > 0 else np.empty((nk, 0), dtype=np.float64)
    a_r = a.reshape(m, n, n)
    b_r = b.reshape(m, n, n)
    c_r = c.reshape(m, n, k) if k > 0 else np.empty((m, n, 0), dtype=np.float64)

    s_int = np.maximum(np.max(np.abs(a_r), axis=2), np.max(np.abs(b_r), axis=2))
    if k > 0:
        s_int = np.maximum(s_int, np.max(np.abs(c_r), axis=2))
    s_bc = np.maximum(np.max(np.abs(ga_r), axis=1), np.max(np.abs(gb_r), axis=1))
    if k > 0:
        s_bc = np.maximum(s_bc, np.max(np.abs(gp_r), axis=1))
    rmax = np.concatenate((s_int.ravel(), s_bc))
    d_row = pow2_inv_vec(rmax)
    if d_row is None:
        return None
    r_norm = np.minimum(1.0, d_row * rmax)
    dr_int = d_row[:m * n].reshape(m, n, 1)
    dr_bc = d_row[m * n:].reshape(nk, 1)

    a_s = dr_int * a_r
    b_s = dr_int * b_r
    c_s = dr_int * c_r
    ga_s = dr_bc * ga_r
    gb_s = dr_bc * gb_r
    gp_s = dr_bc * gp_r

    cmax = np.zeros(nvars, dtype=np.float64)
    cm_y = cmax[:(m + 1) * n].reshape(m + 1, n)
    cm_y[:-1] = np.maximum(cm_y[:-1], np.max(np.abs(a_s), axis=1))
    cm_y[1:] = np.maximum(cm_y[1:], np.max(np.abs(b_s), axis=1))
    cm_y[0] = np.maximum(cm_y[0], np.max(np.abs(ga_s), axis=0))
    cm_y[m] = np.maximum(cm_y[m], np.max(np.abs(gb_s), axis=0))
    if k > 0:
        cmax[(m + 1) * n:] = np.maximum(
            np.max(np.abs(c_s), axis=(0, 1)),
            np.max(np.abs(gp_s), axis=0),
        )
    d_col = pow2_inv_vec(cmax)
    if d_col is None:
        return None
    dc_y = d_col[:(m + 1) * n].reshape(m + 1, n)
    dc_p = d_col[(m + 1) * n:]

    a_eq = a_s * dc_y[:-1, None, :]
    b_eq = b_s * dc_y[1:, None, :]
    c_eq = c_s * dc_p[None, None, :] if k > 0 else c_s
    ga_eq = ga_s * dc_y[0, None, :]
    gb_eq = gb_s * dc_y[m, None, :]
    gp_eq = gp_s * dc_p[None, :] if k > 0 else gp_s

    rs[:nk] = r_norm[m * n:]

    if m == 1:
        fin[:nk, :n] = ga_eq
        fin[:nk, n:2 * n] = gb_eq
        if k > 0:
            fin[:nk, 2 * n:rp] = gp_eq
        fin[nk:, :n] = a_eq[0]
        fin[nk:, n:2 * n] = b_eq[0]
        if k > 0:
            fin[nk:, 2 * n:rp] = c_eq[0]
        rs[nk:] = r_norm[:n]
    else:
        u[:nk, :n] = ga_eq
        u[:nk, 2 * n:3 * n] = gb_eq
        if k > 0:
            u[:nk, 3 * n:cp] = gp_eq
        for blk in range(m1):
            base = blk * n
            u[base + nk:base + rp, :n] = a_eq[blk]
            u[base + nk:base + rp, n:2 * n] = b_eq[blk]
            if k > 0:
                u[base + nk:base + rp, 3 * n:cp] = c_eq[blk]
            rs[nk:rp] = r_norm[base:base + n]

            win = u[base:base + rp]
            for col in range(n):
                pr = col + int(np.argmax(np.abs(win[col:rp, col])))
                pval = float(win[pr, col])
                pmag = abs(pval)
                if not math.isfinite(pval) or pmag == 0.0 or pmag <= 1.0e-14 * float(rs[pr]):
                    return None
                if pr != col:
                    tmp = win[col, col:].copy()
                    win[col, col:] = win[pr, col:]
                    win[pr, col:] = tmp
                    rs[col], rs[pr] = rs[pr], rs[col]
                piv[base + col] = pr
                sub = win[col + 1:rp, col]
                mults = sub / pval
                win[col + 1:rp, col] = mults
                win[col + 1:rp, col + 1:] -= np.outer(mults, win[col, col + 1:])

            l[base:base + n, :] = win[n:rp, :n].T
            rs[:nk] = rs[n:rp]
            if blk + 1 < m1:
                nb = (blk + 1) * n
                u[nb:nb + nk, :n] = u[nb:nb + nk, n:2 * n]
                u[nb:nb + nk, n:2 * n] = 0.0

        nb = m1 * n
        fin[:nk, :] = u[nb:nb + nk, n:cp]
        fin[nk:, :n] = a_eq[m1]
        fin[nk:, n:2 * n] = b_eq[m1]
        if k > 0:
            fin[nk:, 2 * n:rp] = c_eq[m1]
        rs[nk:rp] = r_norm[nb:nb + n]

    piv_off = m1 * n
    for col in range(rp):
        pr = col + int(np.argmax(np.abs(fin[col:rp, col])))
        pval = float(fin[pr, col])
        pmag = abs(pval)
        if not math.isfinite(pval) or pmag == 0.0 or pmag <= 1.0e-14 * float(rs[pr]):
            return None
        if pr != col:
            tmp = fin[col, col:].copy()
            fin[col, col:] = fin[pr, col:]
            fin[pr, col:] = tmp
            rs[col], rs[pr] = rs[pr], rs[col]
        piv[piv_off + col] = pr
        if col + 1 < rp:
            mults = fin[col + 1:rp, col] / pval
            fin[col + 1:rp, col] = mults
            fin[col + 1:rp, col + 1:] -= np.outer(mults, fin[col, col + 1:])
    return (m, n, k, u, l, fin, piv, d_row, d_col)


def abd_solve(fac, rhs):
    m, n, k, u, l, fin, piv, d_row, d_col = fac
    nk = n + k
    rp = n + nk
    cp = n + rp
    m1 = m - 1
    srhs = rhs * d_row
    prhs = np.empty(rp, dtype=np.float64)
    rhs_u = np.empty(m1 * n, dtype=np.float64)
    z = np.empty((m + 1) * n + k, dtype=np.float64)

    prhs[:nk] = srhs[m * n:m * n + nk]
    for blk in range(m1):
        base = blk * n
        prhs[nk:rp] = srhs[base:base + n]
        for c in range(n):
            pr = int(piv[base + c])
            if pr != c:
                prhs[c], prhs[pr] = prhs[pr], prhs[c]
            pc = prhs[c]
            if c + 1 < n:
                prhs[c + 1:n] -= u[base + c + 1:base + n, c] * pc
            prhs[n:rp] -= l[base + c] * pc
        rhs_u[base:base + n] = prhs[:n]
        prhs[:nk] = prhs[n:rp]

    piv_off = m1 * n
    prhs[nk:rp] = srhs[piv_off:piv_off + n]
    for c in range(rp):
        pr = int(piv[piv_off + c])
        if pr != c:
            prhs[c], prhs[pr] = prhs[pr], prhs[c]
        if c + 1 < rp:
            prhs[c + 1:rp] -= fin[c + 1:rp, c] * prhs[c]
    for r in range(rp - 1, -1, -1):
        s = float(np.dot(fin[r, r + 1:rp], prhs[r + 1:rp])) if r + 1 < rp else 0.0
        prhs[r] = (prhs[r] - s) / fin[r, r]
    z[piv_off:piv_off + rp] = prhs

    zm = z[m * n:(m + 1) * n]
    zp = z[(m + 1) * n:]
    for blk in range(m - 2, -1, -1):
        base = blk * n
        for r in range(n - 1, -1, -1):
            urow = u[base + r]
            s = float(np.dot(urow[r + 1:2 * n], z[base + r + 1:base + 2 * n]))
            s += float(np.dot(urow[2 * n:3 * n], zm))
            if k > 0:
                s += float(np.dot(urow[3 * n:cp], zp))
            z[base + r] = (rhs_u[base + r] - s) / urow[r]
    return z * d_col


def fd_perturb(v):
    d = FD_EPS * (1.0 + abs(v))
    vp = v + d
    return vp if (math.isfinite(vp) and (vp - v) != 0.0) else (v - d)


def hermite_eval_point(x, y, f, n, xq):
    lo = int(np.searchsorted(x, xq, side="right")) - 1
    lo = max(0, min(lo, len(x) - 2))
    h = x[lo + 1] - x[lo]
    tv = (xq - x[lo]) / h
    o0, o1 = lo * n, (lo + 1) * n
    y0, y1 = y[o0:o0 + n], y[o1:o1 + n]
    f0, f1 = f[o0:o0 + n], f[o1:o1 + n]
    dy = y1 - y0
    a1 = h * f0
    a2 = 3.0 * dy - h * (2.0 * f0 + f1)
    a3 = h * (f0 + f1) - 2.0 * dy
    return y0 + tv * (a1 + tv * (a2 + tv * a3))


def colloc_residual(fun, bc, x, y, p, m, n, k):
    nx = m + 1
    y2 = y.reshape(nx, n)
    fn2 = fun(x, y2, p)
    if not np.all(np.isfinite(fn2)):
        return None
    h = x[1:] - x[:-1]
    xm = x[:-1] + 0.5 * h
    ym2 = 0.5 * (y2[:-1] + y2[1:]) + (0.125 * h)[:, None] * (fn2[:-1] - fn2[1:])
    fm2 = fun(xm, ym2, p)
    if not np.all(np.isfinite(fm2)):
        return None
    col = (y2[1:] - y2[:-1]) - (h / 6.0)[:, None] * (fn2[:-1] + 4.0 * fm2 + fn2[1:])
    g = bc(y2[0], y2[-1], p)
    res = np.empty(nx * n + k, dtype=np.float64)
    res[:m * n] = col.ravel()
    res[m * n:] = g
    if not np.all(np.isfinite(res)):
        return None
    return res, fn2.ravel(), ym2.ravel(), fm2.ravel()


def fd_vec_jac(fun, x, y2, p, f2, n, k):
    cnt = len(x)
    jy = np.empty((cnt, n, n), dtype=np.float64)
    jp = np.empty((cnt, n, k), dtype=np.float64)
    for col in range(n):
        yp = y2.copy()
        d = FD_EPS * (1.0 + np.abs(yp[:, col]))
        vp = yp[:, col] + d
        bad = (~np.isfinite(vp)) | ((vp - yp[:, col]) == 0.0)
        vp = np.where(bad, yp[:, col] - d, vp)
        inv_d = 1.0 / (vp - yp[:, col])
        yp[:, col] = vp
        f1 = fun(x, yp, p)
        jy[:, :, col] = (f1 - f2) * inv_d[:, None]
    for col in range(k):
        pp = p.copy()
        vj = float(pp[col])
        vp = fd_perturb(vj)
        pp[col] = vp
        f1 = fun(x, y2, pp)
        jp[:, :, col] = (f1 - f2) / (vp - vj)
    return jy, jp


def colloc_jacobian(fun, bc, x, y, p, res, fn, ym, fm, m, n, k):
    nx = m + 1
    nk = n + k
    y2 = y.reshape(nx, n)
    ya, yb = y2[0], y2[-1]
    g0 = res[m * n:]
    ga = np.empty((nk, n), dtype=np.float64)
    gb = np.empty((nk, n), dtype=np.float64)
    gp = np.empty((nk, k), dtype=np.float64)
    for col in range(n):
        t = ya.copy(); vj = float(t[col]); vp = fd_perturb(vj); t[col] = vp
        ga[:, col] = (bc(t, yb, p) - g0) / (vp - vj)
        t = yb.copy(); vj = float(t[col]); vp = fd_perturb(vj); t[col] = vp
        gb[:, col] = (bc(ya, t, p) - g0) / (vp - vj)
    for col in range(k):
        t = p.copy(); vj = float(t[col]); vp = fd_perturb(vj); t[col] = vp
        gp[:, col] = (bc(ya, yb, t) - g0) / (vp - vj)

    h = x[1:] - x[:-1]
    xm = x[:-1] + 0.5 * h
    jn, pn = fd_vec_jac(fun, x, y2, p, fn.reshape(nx, n), n, k)
    jm, pm = fd_vec_jac(fun, xm, ym.reshape(m, n), p, fm.reshape(m, n), n, k)
    h6 = (h / 6.0)[:, None, None]
    h212 = ((h * h) / 12.0)[:, None, None]
    eye = np.eye(n, dtype=np.float64)[None, :, :]
    j0, j1 = jn[:-1], jn[1:]
    a = -eye - h6 * (j0 + 2.0 * jm) - h212 * np.matmul(jm, j0)
    b = eye - h6 * (j1 + 2.0 * jm) + h212 * np.matmul(jm, j1)
    if k > 0:
        p0, p1 = pn[:-1], pn[1:]
        c = -h6 * (p0 + 4.0 * pm + p1) - h212 * np.matmul(jm, p0 - p1)
    else:
        c = np.empty((m, n, 0), dtype=np.float64)
    return a.ravel(), b.ravel(), c.ravel(), ga.ravel(), gb.ravel(), gp.ravel()


def newton_converged(x, res, fm, m, n, k, col_tol, bc_tol):
    h = x[1:] - x[:-1]
    r2 = res[:m * n].reshape(m, n)
    fm2 = fm.reshape(m, n)
    ce = float(np.max(np.abs(1.5 * r2) / (h[:, None] * (1.0 + np.abs(fm2)))))
    be = float(np.max(np.abs(res[m * n:m * n + n + k])))
    return ce <= col_tol and be <= bc_tol


def lobatto_rms(fun, x, y, p, fn, fm, res, m, n):
    y2 = y.reshape(m + 1, n)
    fn2 = fn.reshape(m + 1, n)
    fm2 = fm.reshape(m, n)
    r2_raw = res[:m * n].reshape(m, n)
    h = x[1:] - x[:-1]
    h1 = h[:, None]
    dy = y2[1:] - y2[:-1]
    a1 = h1 * fn2[:-1]
    a2 = 3.0 * dy - h1 * (2.0 * fn2[:-1] + fn2[1:])
    a3 = h1 * (fn2[:-1] + fn2[1:]) - 2.0 * dy
    s1 = y2[:-1] + LOB_T1 * (a1 + LOB_T1 * (a2 + LOB_T1 * a3))
    s3 = y2[:-1] + LOB_T3 * (a1 + LOB_T3 * (a2 + LOB_T3 * a3))
    sp1 = (a1 + LOB_T1 * (2.0 * a2 + 3.0 * LOB_T1 * a3)) / h1
    sp3 = (a1 + LOB_T3 * (2.0 * a2 + 3.0 * LOB_T3 * a3)) / h1
    f1 = fun(x[:-1] + LOB_T1 * h, s1, p)
    f3 = fun(x[:-1] + LOB_T3 * h, s3, p)
    q1 = np.sum(((sp1 - f1) / (1.0 + np.abs(f1))) ** 2, axis=1)
    q2 = np.sum(((1.5 * r2_raw) / (h1 * (1.0 + np.abs(fm2)))) ** 2, axis=1)
    q3 = np.sum(((sp3 - f3) / (1.0 + np.abs(f3))) ** 2, axis=1)
    integ = (49.0 / 180.0) * (q1 + q3) + (16.0 / 45.0) * q2
    return np.sqrt(np.maximum(0.0, integ))


def bvp_solve(fun, bc, x0, y0, p0, n, k, tol, max_nodes):
    x = x0.copy()
    y = y0.copy()
    p = p0.copy()
    col_tol = max(1.0e-13, min(1.0e-4, 0.05 * tol))
    fn = None
    for mesh_it in range(41):
        nx = len(x)
        m = nx - 1
        nk = n + k
        ev = colloc_residual(fun, bc, x, y, p, m, n, k)
        res, fn, ym, fm = ev
        fac = None
        dz = None
        jac_fresh = False
        reuse_cnt = 0
        n_conv = False
        for _ in range(30):
            if fac is None:
                a, b, c, ga, gb, gp = colloc_jacobian(fun, bc, x, y, p, res, fn, ym, fm, m, n, k)
                fac = abd_factor(a, b, c, ga, gb, gp, m, n, k)
                if fac is None:
                    break
                dz = abd_solve(fac, -res)
                jac_fresh = True
                reuse_cnt = 0
            cost0 = float(np.linalg.norm(dz))
            if cost0 == 0.0:
                if newton_converged(x, res, fm, m, n, k, col_tol, tol):
                    n_conv = True
                    break
                if not jac_fresh:
                    fac = None
                    continue
                break
            alpha = 1.0
            accepted = False
            for _ in range(8):
                y_try = y + alpha * dz[:nx * n]
                p_try = p + alpha * dz[nx * n:] if k > 0 else p
                ev2 = colloc_residual(fun, bc, x, y_try, p_try, m, n, k)
                if ev2 is None:
                    alpha *= 0.5
                    continue
                res2, fn2, ym2, fm2 = ev2
                dz_sim = abd_solve(fac, -res2)
                cost1 = float(np.linalg.norm(dz_sim))
                sn_new = max(float(np.linalg.norm(y_try)), float(np.linalg.norm(p_try)) if k > 0 else 0.0)
                step_lim = max(1.0e-30, tol * sn_new)
                ro_base = max(1.0e-30, sn_new)
                conv_ok = newton_converged(x, res2, fm2, m, n, k, col_tol, tol) and cost1 <= step_lim
                ro_ok = (alpha == 1.0 and cost1 <= 1.0e-13 * ro_base
                         and newton_converged(x, res2, fm2, m, n, k, tol, tol))
                if conv_ok or ro_ok or cost1 < (1.0 - 0.1 * alpha) * cost0:
                    y, p, res, fn, ym, fm = y_try, p_try, res2, fn2, ym2, fm2
                    accepted = True
                    if conv_ok or ro_ok:
                        n_conv = True
                        break
                    if alpha == 1.0 and cost1 <= 0.5 * cost0 and reuse_cnt < 4:
                        dz = dz_sim
                        jac_fresh = False
                        reuse_cnt += 1
                    else:
                        fac = None
                        jac_fresh = False
                        reuse_cnt = 0
                    break
                alpha *= 0.5
            if n_conv:
                break
            if not accepted:
                if not jac_fresh:
                    fac = None
                    continue
                break
        rms = lobatto_rms(fun, x, y, p, fn, fm, res, m, n)
        mres = float(np.max(rms))
        bce = float(np.max(np.abs(res[m * n:m * n + nk])))
        if (n_conv and bce <= tol and mres <= tol) or (not n_conv) or mesh_it == 40:
            break
        ins = np.zeros(m, dtype=np.int64)
        for i in range(m):
            x0i, x1i = float(x[i]), float(x[i + 1])
            h = x1i - x0i
            if rms[i] <= tol:
                ins[i] = 0
            elif rms[i] > 100.0 * tol:
                xa, xb = x0i + h / 3.0, x0i + 2.0 * (h / 3.0)
                if x0i < xa < xb < x1i:
                    ins[i] = 2
                elif x0i < x0i + 0.5 * h < x1i:
                    ins[i] = 1
            else:
                if x0i < x0i + 0.5 * h < x1i:
                    ins[i] = 1
        tot = int(np.sum(ins))
        if tot == 0 or nx + tot > max_nodes:
            break
        xn = np.empty(nx + tot, dtype=np.float64)
        yn = np.empty((nx + tot) * n, dtype=np.float64)
        dst = 0
        for i in range(m):
            x0i, h = float(x[i]), float(x[i + 1] - x[i])
            xn[dst] = x0i
            yn[dst * n:(dst + 1) * n] = y[i * n:(i + 1) * n]
            dst += 1
            if ins[i] == 1:
                xn[dst] = x0i + 0.5 * h
                yn[dst * n:(dst + 1) * n] = hermite_eval_point(x, y, fn, n, xn[dst])
                dst += 1
            elif ins[i] == 2:
                h3 = h / 3.0
                xn[dst] = x0i + h3
                yn[dst * n:(dst + 1) * n] = hermite_eval_point(x, y, fn, n, xn[dst])
                dst += 1
                xn[dst] = x0i + 2.0 * h3
                yn[dst * n:(dst + 1) * n] = hermite_eval_point(x, y, fn, n, xn[dst])
                dst += 1
        xn[dst] = x[m]
        yn[dst * n:(dst + 1) * n] = y[m * n:(m + 1) * n]
        x, y = xn, yn
    return x, y, fn, p


def main():
    work = sys.argv[1] if len(sys.argv) > 1 else ""
    if work == "suite20":
        xb = np.linspace(0.0, 1.0, 11)
        yb = np.zeros(22, dtype=np.float64)
        xm = np.linspace(0.0, PI_VAL, 21)
        ym = np.empty(42, dtype=np.float64)
        ym[0::2] = np.cos(2.0 * xm)
        ym[1::2] = -2.0 * np.sin(2.0 * xm)
        pm = np.array([7.0], dtype=np.float64)
        xbl = np.linspace(0.0, 12.0, 13)
        ybl = np.zeros(39, dtype=np.float64)
        ybl[0::3] = xbl
        ybl[1::3] = 1.0
        empty = np.empty(0, dtype=np.float64)

        def bratu_ode(_x, y2, _p):
            out = np.empty_like(y2)
            out[:, 0] = y2[:, 1]
            out[:, 1] = -np.exp(y2[:, 0])
            return out

        def bratu_bc(ya, yb, _p):
            return np.array([ya[0], yb[0]], dtype=np.float64)

        def mathieu_ode(x, y2, p):
            out = np.empty_like(y2)
            out[:, 0] = y2[:, 1]
            out[:, 1] = -(p[0] - 10.0 * np.cos(2.0 * x)) * y2[:, 0]
            return out

        def mathieu_bc(ya, yb, _p):
            return np.array([ya[1], yb[1], ya[0] - 1.0], dtype=np.float64)

        def blasius_ode(_x, y2, _p):
            out = np.empty_like(y2)
            out[:, 0] = y2[:, 1]
            out[:, 1] = y2[:, 2]
            out[:, 2] = -0.5 * y2[:, 0] * y2[:, 2]
            return out

        def blasius_bc(ya, yb, _p):
            return np.array([ya[0], ya[1], yb[1] - 1.0], dtype=np.float64)

        t0 = time.perf_counter_ns()
        for _ in range(20):
            s1 = bvp_solve(bratu_ode, bratu_bc, xb, yb, empty, 2, 0, 1.0e-6, 15000)
            s2 = bvp_solve(mathieu_ode, mathieu_bc, xm, ym, pm, 2, 1, 1.0e-6, 15000)
            s3 = bvp_solve(blasius_ode, blasius_bc, xbl, ybl, empty, 3, 0, 1.0e-6, 15000)
        ns = time.perf_counter_ns() - t0
        e1a = hermite_eval_point(s1[0], s1[1], s1[2], 2, 0.5)
        e1b = hermite_eval_point(s1[0], s1[1], s1[2], 2, 0.0)
        e2 = hermite_eval_point(s2[0], s2[1], s2[2], 2, PI_VAL)
        e3a = hermite_eval_point(s3[0], s3[1], s3[2], 3, 0.0)
        e3b = hermite_eval_point(s3[0], s3[1], s3[2], 3, 12.0)
        vals = [e1a[0], e1b[1], s2[3][0], e2[0], e3a[2], e3b[0]]
        print(f"CHECK {digest_vec(vals)} {len(s1[0]) + len(s2[0]) + len(s3[0])} {ns}")
    elif work == "layer":
        xl = np.linspace(-1.0, 1.0, 21)
        yl = np.empty(42, dtype=np.float64)
        yl[0::2] = np.cos(PI_VAL * xl) + xl
        yl[1::2] = -PI_VAL * np.sin(PI_VAL * xl) + 1.0
        empty = np.empty(0, dtype=np.float64)

        def layer_ode(x, y2, _p):
            eps = 1.0e-3
            rhs = -eps * (PI_VAL ** 2) * np.cos(PI_VAL * x) - PI_VAL * x * np.sin(PI_VAL * x)
            out = np.empty_like(y2)
            out[:, 0] = y2[:, 1]
            out[:, 1] = (rhs - x * y2[:, 1]) / eps
            return out

        def layer_bc(ya, yb, _p):
            return np.array([ya[0] + 2.0, yb[0]], dtype=np.float64)

        t0 = time.perf_counter_ns()
        s = bvp_solve(layer_ode, layer_bc, xl, yl, empty, 2, 0, 1.0e-8, 15000)
        ns = time.perf_counter_ns() - t0
        xqs = [-0.5, -0.05, -0.02, 0.0, 0.02, 0.05, 0.5]
        ys = np.concatenate([hermite_eval_point(s[0], s[1], s[2], 2, xq) for xq in xqs])
        print(f"CHECK {digest_vec(ys)} {len(s[0])} {ns}")
    elif work == "abd50":
        m, n, k = 500, 4, 2
        nk = n + k
        dim = (m + 1) * n + k
        s = 12345
        a, s = fill_rand(m * n * n, s)
        b, s = fill_rand(m * n * n, s)
        c, s = fill_rand(m * n * k, s)
        ga, s = fill_rand(nk * n, s)
        gb, s = fill_rand(nk * n, s)
        gp, s = fill_rand(nk * k, s)
        rhs, _ = fill_rand(dim, s)
        for i in range(m):
            for r in range(n):
                a[i * n * n + r * n + r] -= 4.0
                b[i * n * n + r * n + r] += 4.0
        t0 = time.perf_counter_ns()
        z = None
        for _ in range(50):
            fac = abd_factor(a, b, c, ga, gb, gp, m, n, k)
            z = abd_solve(fac, rhs)
        ns = time.perf_counter_ns() - t0
        print(f"CHECK {digest_vec(z)} 50 {ns}")


if __name__ == "__main__":
    main()
