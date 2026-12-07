"""Python/NumPy arm for the 6-language SDP benchmark (same algorithms & workloads)."""
import math
import sys
import time
import numpy as np


def mix(h: int, x: float, scale: float) -> int:
    v = scale * x
    q = int(v + (-0.5 if v < 0.0 else 0.5))
    return (h * 65599 + q) & 2147483647


def sym_mat(n: int, seed: int) -> np.ndarray:
    a = np.zeros((n, n), dtype=np.float64)
    for i in range(n):
        for j in range(i, n):
            k = i * 131 + j * 17 + seed
            h = ((k ^ (k >> 7)) * 2654435761) & 2147483647
            v = (h % 20001) / 10000.0 - 1.0
            if i == j:
                a[i, i] = 2.0 * v
            else:
                a[i, j] = v
                a[j, i] = v
    return a


def svec(m: np.ndarray) -> np.ndarray:
    n = m.shape[0]
    iu = np.triu_indices(n)
    v = m[iu].copy()
    mask = iu[0] != iu[1]
    v[mask] *= math.sqrt(2.0)
    return v


def smat(v: np.ndarray, n: int) -> np.ndarray:
    m = np.zeros((n, n), dtype=np.float64)
    iu = np.triu_indices(n)
    vals = v.copy()
    mask = iu[0] != iu[1]
    vals[mask] *= 1.0 / math.sqrt(2.0)
    m[iu] = vals
    m[(iu[1], iu[0])] = vals
    return m


def project_psd_svec(v: np.ndarray, n: int) -> np.ndarray:
    m = smat(v, n)
    d, q = np.linalg.eigh(m)
    pos = d > 0.0
    npos = int(np.sum(pos))
    if npos == 0:
        return np.zeros_like(v)
    if npos == n:
        return v.copy()
    if npos * 2 <= n:
        qp = q[:, pos]
        mp = (qp * d[pos]) @ qp.T
        return svec(mp)
    neg = d < 0.0
    qn = q[:, neg]
    mn = (qn * (-d[neg])) @ qn.T
    return v + svec(mn)


def solve_admm(n: int, c_mat: np.ndarray, amats: list[np.ndarray], b_vec: np.ndarray,
               tol: float = 1e-6, max_iters: int = 5000):
    m = len(amats)
    p = n * (n + 1) // 2
    c_sv = svec(c_mat)
    a_mat = np.vstack([svec(ai) for ai in amats])
    # Cone-preserving Ruiz equilibration (5 sweeps)
    d_row = np.ones(m, dtype=np.float64)
    e_cone = 1.0
    a_eq = a_mat.copy()
    for _ in range(5):
        rn = np.linalg.norm(a_eq, axis=1)
        mask = rn > 1e-8
        sc = np.ones(m, dtype=np.float64)
        sc[mask] = np.clip(1.0 / np.sqrt(rn[mask]), 1e-4, 1e4)
        a_eq *= sc[:, None]
        d_row *= sc
        crms = float(np.linalg.norm(a_eq)) / math.sqrt(p)
        if crms > 1e-8:
            es = min(1e4, max(1e-4, 1.0 / math.sqrt(crms)))
            a_eq *= es
            e_cone *= es
    b0 = d_row * b_vec
    nb = float(np.linalg.norm(b0))
    sig_b = min(1e4, max(1e-4, 1.0 / nb)) if nb > 1e-8 else 1.0
    b_eq = b0 * sig_b
    c0 = c_sv * e_cone
    nc = float(np.linalg.norm(c0))
    sig_c = min(1e4, max(1e-4, 1.0 / nc)) if nc > 1e-8 else 1.0
    c_eq = c0 * sig_c
    k_mat = np.eye(m, dtype=np.float64) + a_eq @ a_eq.T
    lk = np.linalg.cholesky(k_mat)

    def solve_m0(ry: np.ndarray, rx: np.ndarray):
        rhs = ry - a_eq @ rx
        zy = np.linalg.solve(lk.T, np.linalg.solve(lk, rhs))
        return zy, rx + a_eq.T @ zy

    gy, gx = solve_m0(-b_eq, c_eq)
    gam = 1.0 - float(b_eq @ gy) + float(c_eq @ gx)
    bnorm = float(np.max(np.abs(b_vec)))
    cnorm = float(np.linalg.norm(c_sv))

    def drs_step(z: np.ndarray):
        y = z[:m]
        zx = z[m:m + p]
        zt = float(z[m + p])
        x = project_psd_svec(zx, n)
        s = x - zx
        tau = max(0.0, zt)
        kap = tau - zt
        qy, qx = solve_m0(y, x + s)
        tt = (tau + kap - float(b_eq @ qy) + float(c_eq @ qx)) / gam
        ty = qy - tt * gy
        tx = qx - tt * gx
        yn = 1.5 * ty - 0.5 * y
        zxn = zx + 1.5 * (tx - x)
        ztn = zt + 1.5 * (tt - tau)
        tz = np.empty_like(z)
        tz[:m] = yn
        tz[m:m + p] = zxn
        tz[m + p] = ztn
        return tz, y, x, s, tau, kap

    nv = m + p + 1
    z = np.zeros(nv, dtype=np.float64)
    z[m + p] = 1.0
    z_prev = z.copy()
    g_prev = np.zeros(nv, dtype=np.float64)
    tz_safe = z.copy()
    gn_safe = 1.0
    dz_h: list[np.ndarray] = []
    dg_h: list[np.ndarray] = []
    tried_aa = False
    it = 0
    while it <= max_iters:
        tz, yk, xk, sk, tau, kap = drs_step(z)
        g = tz - z
        gn = float(np.linalg.norm(g))
        if tried_aa and gn > 1.2 * gn_safe:
            z = tz_safe.copy()
            dz_h.clear()
            dg_h.clear()
            tried_aa = False
            continue
        if it >= max_iters or (it > 0 and it % 25 == 0):
            if tau > 1e-6 * max(1.0, kap):
                x_sv = xk * (e_cone / (sig_b * tau))
                y_v = (d_row * yk) / (sig_c * tau)
                s_sv = sk / (sig_c * e_cone * tau)
                rp = float(np.max(np.abs(a_mat @ x_sv - b_vec))) / (1.0 + bnorm)
                rd = float(np.linalg.norm(a_mat.T @ y_v + s_sv - c_sv)) / (1.0 + cnorm)
                pobj = float(c_sv @ x_sv)
                dobj = float(b_vec @ y_v)
                gap = abs(pobj - dobj) / (1.0 + abs(pobj) + abs(dobj))
                if rp <= tol and rd <= tol and gap <= tol:
                    return pobj, dobj, smat(x_sv, n), y_v
        if it >= max_iters:
            raise RuntimeError("ADMM did not converge")
        if it > 0:
            dz_h.insert(0, z - z_prev)
            dg_h.insert(0, g - g_prev)
            if len(dg_h) > 8:
                dz_h.pop()
                dg_h.pop()
        z_nxt = tz
        did_aa = False
        k = len(dg_h)
        if k > 0:
            ym = np.column_stack(dg_h)
            sm = np.column_stack(dz_h)
            gm = ym.T @ ym
            reg = 1e-12 * (float(np.trace(gm)) + 1e-16)
            gm[np.diag_indices(k)] += reg
            try:
                lm = np.linalg.cholesky(gm)
                gam_aa = np.linalg.solve(lm.T, np.linalg.solve(lm, ym.T @ g))
                z_aa = tz - (sm + ym) @ gam_aa
                if np.all(np.isfinite(z_aa)):
                    z_nxt = z_aa
                    did_aa = True
            except np.linalg.LinAlgError:
                pass
        if not did_aa:
            dz_h.clear()
            dg_h.clear()
        z_prev = z
        g_prev = g
        tz_safe = tz
        gn_safe = gn
        z = z_nxt
        tried_aa = did_aa
        unorm = float(np.linalg.norm(z))
        if unorm > 1e3 or (0.0 < unorm < 1e-3):
            sc_u = 10.0 / unorm
            z *= sc_u
            z_prev *= sc_u
            g_prev *= sc_u
            tz_safe *= sc_u
            gn_safe *= sc_u
            dz_h = [v * sc_u for v in dz_h]
            dg_h = [v * sc_u for v in dg_h]
        it += 1
    raise RuntimeError("ADMM did not converge")


def solve_ipm(n: int, c_mat: np.ndarray, amats: list[np.ndarray], b_vec: np.ndarray,
              tol: float = 1e-10, max_iters: int = 80):
    m = len(amats)
    bnorm = float(np.max(np.abs(b_vec)))
    cnorm = float(np.linalg.norm(c_mat))
    amax = max(float(np.linalg.norm(ai)) for ai in amats)
    bp = max(1.0, math.sqrt(n) * max(1.0, max((1.0 + abs(b_vec[i])) / (1.0 + float(np.linalg.norm(amats[i]))) for i in range(m))))
    bd = max(1.0, max(cnorm, amax))
    x = bp * np.eye(n, dtype=np.float64)
    y = np.zeros(m, dtype=np.float64)
    s = bd * np.eye(n, dtype=np.float64)
    a_flat = np.vstack([ai.ravel() for ai in amats])

    for _ in range(max_iters + 1):
        rp = b_vec - a_flat @ x.ravel()
        rd = c_mat - s - (y @ a_flat).reshape(n, n)
        pobj = float(np.sum(c_mat * x))
        dobj = float(b_vec @ y)
        comp = float(np.sum(x * s))
        mu = max(0.0, comp) / n
        rel_p = float(np.max(np.abs(rp))) / (1.0 + bnorm)
        rel_d = float(np.linalg.norm(rd)) / (1.0 + cnorm)
        obj_sc = max(1.0, 0.05 * (abs(pobj) + abs(dobj)))
        rel_g = abs(pobj - dobj) / obj_sc
        rel_c = abs(comp) / obj_sc
        if rel_p <= tol and rel_d <= tol and rel_g <= tol and rel_c <= 2.0 * tol:
            return pobj, dobj, x, y

        lx = np.linalg.cholesky(x)
        ls = np.linalg.cholesky(s)
        ls_inv = np.linalg.solve(ls, np.eye(n, dtype=np.float64))
        sinv = ls_inv.T @ ls_inv
        bs = np.empty((m, n * n), dtype=np.float64)
        for j in range(m):
            bs[j] = ((ls_inv @ amats[j]) @ lx).ravel()
        m_mat = bs @ bs.T
        lm = np.linalg.cholesky(m_mat)

        xrd = x @ rd
        waff = -x - xrd @ sinv
        haff = rp - a_flat @ waff.ravel()
        dy_a = np.linalg.solve(lm.T, np.linalg.solve(lm, haff))
        ds_a = rd - (dy_a @ a_flat).reshape(n, n)
        dx_a = -x - (x @ ds_a) @ sinv
        dx_a = 0.5 * (dx_a + dx_a.T)

        lx_inv = np.linalg.solve(lx, np.eye(n, dtype=np.float64))
        lp = float(np.linalg.eigvalsh(0.5 * ((lx_inv @ dx_a @ lx_inv.T) + (lx_inv @ dx_a @ lx_inv.T).T))[0])
        ld = float(np.linalg.eigvalsh(0.5 * ((ls_inv @ ds_a @ ls_inv.T) + (ls_inv @ ds_a @ ls_inv.T).T))[0])
        ap_a = min(1.0, -1.0 / lp) if lp < 0.0 else 1.0
        ad_a = min(1.0, -1.0 / ld) if ld < 0.0 else 1.0
        mu_a = max(0.0, float(np.sum((x + ap_a * dx_a) * (s + ad_a * ds_a)))) / n
        rat = min(1.0, mu_a / mu) if mu > 0.0 else 0.0
        sig0 = min(0.8, rat ** 3)
        amin = min(ap_a, ad_a)
        sigma = max(sig0, 0.25) if amin < 0.1 else sig0
        eta = ap_a * ad_a if amin < 0.1 else 1.0

        dxds = dx_a @ ds_a
        wcor = sigma * mu * sinv - x - (xrd + eta * dxds) @ sinv
        hcor = rp - a_flat @ wcor.ravel()
        dy = np.linalg.solve(lm.T, np.linalg.solve(lm, hcor))
        ds = rd - (dy @ a_flat).reshape(n, n)
        dx = sigma * mu * sinv - x - (x @ ds + eta * dxds) @ sinv
        dx = 0.5 * (dx + dx.T)

        lp = float(np.linalg.eigvalsh(0.5 * ((lx_inv @ dx @ lx_inv.T) + (lx_inv @ dx @ lx_inv.T).T))[0])
        ld = float(np.linalg.eigvalsh(0.5 * ((ls_inv @ ds @ ls_inv.T) + (ls_inv @ ds @ ls_inv.T).T))[0])
        ap_m = min(1.0, -1.0 / lp) if lp < 0.0 else 1.0
        ad_m = min(1.0, -1.0 / ld) if ld < 0.0 else 1.0
        gam = 0.99 if min(ap_m, ad_m) > 0.5 else 0.98
        ap = min(1.0, gam * ap_m)
        ad = min(1.0, gam * ad_m)
        x = 0.5 * ((x + ap * dx) + (x + ap * dx).T)
        y = y + ad * dy
        s = 0.5 * ((s + ad * ds) + (s + ad * ds).T)
    raise RuntimeError("IPM did not converge")


def make_fixtures():
    # W1: 48-node weighted Max-Cut
    n48 = 48
    c48 = np.zeros((n48, n48), dtype=np.float64)
    for i in range(n48):
        v1 = (i + 1) % n48
        v2 = (i + 3) % n48
        v3 = (i * 7 + 17) % n48
        if v3 == i:
            v3 = (i + 2) % n48
        w1 = 1.0 + 0.25 * ((i + 17) % 5)
        w2 = 0.5 + 0.3 * ((i * 3 + 1) % 7)
        w3 = 0.75 + 0.2 * ((i * 5 + 2) % 6)
        for v, w in ((v1, w1), (v2, w2), (v3, w3)):
            q = 0.25 * w
            c48[i, i] -= q
            c48[v, v] -= q
            c48[i, v] += q
            c48[v, i] += q
    a48 = []
    for i in range(n48):
        ei = np.zeros((n48, n48), dtype=np.float64)
        ei[i, i] = 1.0
        a48.append(ei)
    b48 = np.ones(n48, dtype=np.float64)

    # W2: 20x20, m=24 dense feasible SDP
    n20, m24 = 20, 24
    a24 = [sym_mat(n20, 100 + i * 37) for i in range(m24)]
    xt = 0.05 * sym_mat(n20, 7) + 1.5 * np.eye(n20, dtype=np.float64)
    st = 0.05 * sym_mat(n20, 13) + 1.5 * np.eye(n20, dtype=np.float64)
    b24 = np.array([float(np.sum(ai * xt)) for ai in a24], dtype=np.float64)
    c20 = st.copy()
    for i in range(m24):
        yi = ((i * 13 + 7) % 19) / 10.0 - 0.9
        c20 += yi * a24[i]

    # W3: 200 x 32x32 symmetric matrices
    batch32 = [sym_mat(32, 500 + i * 19) for i in range(200)]
    return (c48, a48, b48), (c20, a24, b24), batch32


def run_workload(job: str, fx) -> int:
    if job == "admm_maxcut48":
        c48, a48, b48 = fx[0]
        pobj, dobj, x, y = solve_admm(48, c48, a48, b48)
        h = mix(19, pobj, 1e3)
        h = mix(h, dobj, 1e3)
        h = mix(h, float(np.trace(x)), 1e3)
        return mix(h, float(np.sum(y)), 1e3)
    if job == "ipm_dense20":
        c20, a24, b24 = fx[1]
        pobj, dobj, x, y = solve_ipm(20, c20, a24, b24)
        h = mix(19, pobj, 1e8)
        h = mix(h, dobj, 1e8)
        for v in y:
            h = mix(h, float(v), 1e4)
        for i in range(20):
            h = mix(h, float(x[i, i]), 1e4)
        return h
    if job == "psd_proj32":
        h = 19
        for m in fx[2]:
            d, q = np.linalg.eigh(m)
            pos = d > 0.0
            npos = int(np.sum(pos))
            if npos == 0:
                mp = np.zeros_like(m)
            elif npos == 32:
                mp = m.copy()
            elif npos * 2 <= 32:
                qp = q[:, pos]
                mp = (qp * d[pos]) @ qp.T
            else:
                neg = d < 0.0
                qn = q[:, neg]
                mp = m + (qn * (-d[neg])) @ qn.T
            h = mix(h, float(np.trace(mp)), 1e6)
            h = mix(h, float(np.linalg.norm(mp)), 1e6)
        return h
    raise SystemExit(f"unknown workload: {job}")


def main() -> int:
    if len(sys.argv) != 4:
        return 2
    job = sys.argv[1]
    reps = int(sys.argv[2])
    warm = int(sys.argv[3])
    fx = make_fixtures()
    ck = 0
    for _ in range(warm):
        ck = run_workload(job, fx)
    t0 = time.perf_counter_ns()
    for _ in range(reps):
        ck = run_workload(job, fx)
    ms = (time.perf_counter_ns() - t0) / (1e6 * reps)
    print(f"WORKLOAD {job} MS {ms} CHECKSUM {ck}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
