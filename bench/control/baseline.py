# Independent Python/NumPy reference for the six-language Control Theory, DARE/LQR & ADMM MPC benchmark.
import math
import sys
import numpy as np


def fold_q(h, x, scale):
    v = float(x) * scale
    q = int(v + (-0.5 if v < 0.0 else 0.5))
    return (h * 65599 + q) & 0x7FFFFFFF


def fold_vec(h, arr, scale):
    for x in arr.ravel():
        h = fold_q(h, x, scale)
    return h


def solve_dare_sda(A, B, Q, R):
    n = A.shape[0]
    G = B @ np.linalg.solve(R, B.T)
    G = 0.5 * (G + G.T)
    Ak = A.copy()
    Hk = 0.5 * (Q + Q.T)
    I = np.eye(n)
    for it in range(60):
        W = I + G @ Hk
        X12 = np.linalg.solve(W, np.hstack([Ak, G]))
        X1, X2 = X12[:, :n], X12[:, n:]
        An = Ak @ X1
        Gn = G + Ak @ X2 @ Ak.T
        Gn = 0.5 * (Gn + Gn.T)
        Hn = Hk + Ak.T @ Hk @ X1
        Hn = 0.5 * (Hn + Hn.T)
        diff = np.linalg.norm(Hn - Hk, np.inf)
        hnorm = max(1.0, np.linalg.norm(Hn, np.inf))
        anorm = np.linalg.norm(An, np.inf)
        Ak, G, Hk = An, Gn, Hn
        if diff <= 1e-13 * hnorm and (anorm < 1e-10 or (it >= 4 and diff == 0.0)):
            break
    S = R + B.T @ Hk @ B
    S = 0.5 * (S + S.T)
    K = np.linalg.solve(S, B.T @ Hk @ A)
    return Hk, K


def expm_pade6(M):
    n = M.shape[0]
    n1 = np.linalg.norm(M, 1)
    I = np.eye(n)
    if n1 == 0.0:
        return I
    s = 0
    pow2 = 1.0
    while n1 > 0.25 * pow2 and s < 60:
        s += 1
        pow2 *= 2.0
    X = M / pow2
    X2 = X @ X
    X4 = X2 @ X2
    X6 = X2 @ X4
    U = X @ (332640.0 * I + 10080.0 * X2 + 42.0 * X4)
    V = 665280.0 * I + 75600.0 * X2 + 840.0 * X4 + X6
    E = I + np.linalg.solve(V - U, 2.0 * U)
    for _ in range(s):
        E = E @ E
    return E


def c2d_zoh(A, B, dt):
    n, m = B.shape
    M = np.zeros((n + m, n + m))
    M[:n, :n] = A * dt
    M[:n, n:] = B * dt
    E = expm_pade6(M)
    return E[:n, :n], E[:n, n:]


def run_dare():
    h = 0
    for t in range(100):
        A = np.zeros((8, 8))
        B = np.zeros((8, 3))
        s = 0.002 * t
        for j in range(4):
            r0, r1 = j * 2, j * 2 + 1
            ang = 0.12 + 0.05 * j + s
            rad = (1.03 + 0.0004 * t) if j == 0 else (0.96 - 0.02 * j)
            ca, sa = rad * math.cos(ang), rad * math.sin(ang)
            A[r0, r0], A[r0, r1] = ca, sa
            A[r1, r0], A[r1, r1] = -sa, ca
            if j < 3:
                A[r0, (j + 1) * 2] = 0.04 + 0.0005 * t
            c0, c1 = j % 3, (j + 1) % 3
            g = 0.20 + 0.001 * t
            B[r0, c0], B[r1, c0], B[r1, c1] = 0.25 * g, g, 0.35 * g
        Q = np.diag([1.0 + 0.25 * i + 0.01 * t for i in range(8)])
        R = np.diag([0.20 + s, 0.30 + s, 0.25 + s])
        _, K = solve_dare_sda(A, B, Q, R)
        h = fold_vec(h, K, 1e6)
    return h


def run_mpc():
    n, m, N, nu, nx, nc = 4, 1, 15, 15, 60, 45
    Ac_sys = np.array([[0, 1, 0, 0], [0, -0.1, -0.981, 0], [0, 0, 0, 1], [0, 0.2, 21.582, 0]], dtype=float)
    Bc_sys = np.array([[0], [1], [0], [-2]], dtype=float)
    Ad, Bd = c2d_zoh(Ac_sys, Bc_sys, 0.05)
    Q = np.diag([2.0, 0.2, 15.0, 0.5])
    R = np.array([[0.05]])
    PN, Kinf = solve_dare_sda(Ad, Bd, Q, R)
    Acl = Ad - Bd @ Kinf
    Sx = np.zeros((nx, n))
    Sv = np.zeros((nx, nu))
    Ap = np.eye(n)
    apb = []
    for k in range(N):
        apb.append((Ap @ Bd).ravel())
        Ap = Ap @ Acl
        Sx[k * n:(k + 1) * n, :] = Ap
    for k in range(N):
        for j in range(k + 1):
            Sv[k * n:(k + 1) * n, j] = apb[k - j]
    Ux = np.zeros((nu, n))
    Uv = np.eye(nu)
    Ux[0, :] = -Kinf[0]
    for k in range(1, N):
        Ux[k, :] = -(Kinf[0] @ Sx[(k - 1) * n:k * n, :])
        Uv[k, :] -= Kinf[0] @ Sv[(k - 1) * n:k * n, :]
    Hs = np.eye(nu)

    Ac = np.zeros((nc, nu))
    Off = np.zeros((nc, n))
    scales = np.zeros(nc)
    clo = np.zeros(nc)
    chi = np.zeros(nc)
    smap = np.zeros(nc, dtype=int)
    for k in range(N):
        sc = 1.0 / np.linalg.norm(Uv[k, :])
        Ac[k, :] = Uv[k, :] * sc
        Off[k, :] = Ux[k, :]
        scales[k] = sc
        clo[k], chi[k] = -4.5, 4.5
        smap[k] = k + 1 if k + 1 < N else k
    row = N
    for k in range(N):
        for coord, bnd in ((0, 0.6), (2, 0.30)):
            q = k * n + coord
            sc = 1.0 / np.linalg.norm(Sv[q, :])
            Ac[row, :] = Sv[q, :] * sc
            Off[row, :] = Sx[q, :]
            scales[row] = sc
            clo[row], chi[row] = -bnd, bnd
            smap[row] = row + 2 if k + 1 < N else row
            row += 1
    gram = Ac.T @ Ac
    gram = 0.5 * (gram + gram.T)
    rho0 = min(1e4, max(0.05, float(nu) / nc))
    LM0 = np.linalg.cholesky(Hs + 1e-6 * np.eye(nu) + rho0 * gram)
    inv_L0 = np.linalg.inv(LM0)
    M_inv0 = inv_L0.T @ inv_L0

    x = np.array([-0.15, 0.0, 0.06, 0.0])
    vw = np.zeros(nu)
    zw = np.zeros(nc)
    yw = np.zeros(nc)
    has_warm = False
    h = 0
    AcT = Ac.T
    bd_v = Bd.ravel()
    zeros_nc = np.zeros(nc)
    for step in range(400):
        if step % 40 == 0:
            sgn = 1.0 if ((step // 40) & 1) == 0 else -1.0
            x[1] += sgn * 0.12
            x[2] += sgn * 0.14
            x[3] += sgn * 0.18
        off = Off @ x
        lsc = scales * (clo - off)
        hsc = scales * (chi - off)
        v_unc = np.max(np.abs(np.clip(zeros_nc, lsc, hsc)) / scales)
        if v_unc == 0.0:
            v, z, y = np.zeros(nu), np.zeros(nc), np.zeros(nc)
        else:
            if has_warm:
                v, z, y = vw.copy(), zw.copy(), yw.copy()
            else:
                v, z, y = np.zeros(nu), np.clip(zeros_nc, lsc, hsc), np.zeros(nc)
            rho = rho0
            inv_rho = 1.0 / rho
            M_inv = M_inv0
            adapts = 0
            for it in range(1, 10001):
                rhs = 1e-6 * v + AcT @ (rho * z - y)
                vt = M_inv @ rhs
                v = 1.6 * vt - 0.6 * v
                zhat = 1.6 * (Ac @ vt) - 0.6 * z
                znew = np.clip(zhat + inv_rho * y, lsc, hsc)
                y = y + rho * (zhat - znew)
                z = znew
                if it <= 3 or it % 5 == 0 or it == 10000:
                    av = Ac @ v
                    rp = max(
                        float(np.max(np.abs(av - np.clip(av, lsc, hsc)) / scales)),
                        float(np.max(np.abs(av - z) / scales)),
                    )
                    ps = max(1.0, float(np.max(np.maximum(np.abs(av), np.abs(z)) / scales)))
                    hv = Hs @ v
                    aty = AcT @ y
                    rd = float(np.max(np.abs(hv + aty)))
                    ds = max(1.0, float(np.max(np.maximum(np.abs(hv), np.abs(aty)))))
                    rpn, rdn = rp / ps, rd / ds
                    if rpn <= 1e-8 and rdn <= 1e-8:
                        break
                    if it >= 50 and it % 50 == 0 and adapts < 40:
                        ratio = math.sqrt(max(rpn, 1e-15) / max(rdn, 1e-15))
                        cand = min(1e6, max(1e-6, rho * ratio))
                        if cand > 2.5 * rho or cand < 0.4 * rho:
                            rho = cand
                            inv_rho = 1.0 / rho
                            LM = np.linalg.cholesky(Hs + 1e-6 * np.eye(nu) + rho * gram)
                            inv_L = np.linalg.inv(LM)
                            M_inv = inv_L.T @ inv_L
                        adapts += 1
        u0 = float(Ux[0, :] @ x + Uv[0, :] @ v)
        vw[:-1] = v[1:]
        vw[-1] = 0.0
        zw = z[smap] * (scales / scales[smap])
        yw = y[smap] * (scales[smap] / scales)
        has_warm = True
        x = Ad @ x + bd_v * u0
        h = fold_q(h, u0, 1e5)
        h = fold_vec(h, x, 1e5)
    return h


def run_bode():
    A = np.zeros((8, 8))
    B = np.zeros((8, 3))
    C = np.zeros((3, 8))
    D = np.diag([0.05, 0.05, 0.05])
    for k in range(4):
        r0, r1 = k * 2, k * 2 + 1
        wn, zeta = 1.5 + 2.2 * k, 0.18 + 0.06 * k
        A[r0, r1] = 1.0
        A[r1, r0] = -wn * wn
        A[r1, r1] = -2.0 * zeta * wn
        if k < 3:
            A[r1, (k + 1) * 2] = 0.6
        B[r1, k % 3] = 1.0
        B[r1, (k + 1) % 3] = 0.3
    for i in range(3):
        C[i, i * 2] = 1.0
        C[i, i * 2 + 2] = 0.4
    h = 0
    for i in range(10):
        ad, bd = c2d_zoh(A, B, 0.01 * (i + 1))
        h = fold_vec(h, ad, 1e6)
        h = fold_vec(h, bd, 1e6)
    lw0 = math.log(0.1)
    dlw = (math.log(1000.0) - lw0) / 999.0
    I = np.eye(8, dtype=np.complex128)
    Ac = A.astype(np.complex128)
    Bc = B.astype(np.complex128)
    for f in range(1000):
        w = math.exp(lw0 + f * dlw)
        X = np.linalg.solve(1j * w * I - Ac, Bc)
        G = C @ X + D
        h = fold_vec(h, G.real, 1e6)
        h = fold_vec(h, G.imag, 1e6)
    return h


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(2)
    w = sys.argv[1]
    if w == "dare":
        print(f"CHECK {run_dare()}")
    elif w == "mpc":
        print(f"CHECK {run_mpc()}")
    elif w == "bode":
        print(f"CHECK {run_bode()}")
    else:
        sys.exit(2)
