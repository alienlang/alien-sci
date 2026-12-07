# Apples-to-apples Python/NumPy baseline for the 6-language EM & acoustic FDTD benchmark.
import math
import sys
import time
import numpy as np


def ricker(amp: float, t0: float, f0: float, t: float) -> float:
    u = 3.141592653589793 * f0 * (t - t0)
    u2 = u * u
    return amp * (1.0 - 2.0 * u2) * math.exp(-u2)


def cpml_coeffs(n: int, pml: int, d: float, dt: float, c_ref: float):
    kap_max = 1.5
    sig_max = 3.2 * kap_max * c_ref / d
    alp_max = 0.04 * c_ref / d
    pf = float(pml)
    be = np.zeros(n, dtype=np.float64)
    ae = np.zeros(n, dtype=np.float64)
    kei = np.ones(n, dtype=np.float64)
    bh = np.zeros(n, dtype=np.float64)
    ah = np.zeros(n, dtype=np.float64)
    khi = np.ones(n, dtype=np.float64)
    for i in range(n):
        xie = (pml - i) / pf if i < pml else ((i - (n - 1 - pml)) / pf if i >= n - pml else 0.0)
        if xie > 0.0:
            x3 = xie * xie * xie
            sig = sig_max * x3
            kap = 1.0 + (kap_max - 1.0) * x3
            alp = alp_max * (1.0 - xie)
            b = math.exp(-(sig / kap + alp) * dt)
            den = sig * kap + kap * kap * alp
            be[i] = b
            ae[i] = (sig / den) * (b - 1.0) if den > 0.0 else 0.0
            kei[i] = 1.0 / kap
        xih = 0.0
        if i < n - 1:
            if i < pml:
                xih = (pf - (i + 0.5)) / pf
            elif i >= n - 1 - pml:
                xih = ((i + 0.5) - (n - 1 - pml)) / pf
        if xih > 0.0:
            x3 = xih * xih * xih
            sig = sig_max * x3
            kap = 1.0 + (kap_max - 1.0) * x3
            alp = alp_max * (1.0 - xih)
            b = math.exp(-(sig / kap + alp) * dt)
            den = sig * kap + kap * kap * alp
            bh[i] = b
            ah[i] = (sig / den) * (b - 1.0) if den > 0.0 else 0.0
            khi[i] = 1.0 / kap
    return be, ae, kei, bh, ah, khi


def quant(x: float, scale: float) -> int:
    return int(x * scale + (-0.5 if x < 0.0 else 0.5))


def print_result(ms: float, arr: np.ndarray) -> None:
    flat = arr.ravel()
    n = flat.size
    sq = float(np.dot(flat, flat))
    weights = (1 + (np.arange(n, dtype=np.int64) % 101)).astype(np.float64)
    w = float(np.dot(flat, weights))
    rms = math.sqrt(sq / n)
    wm = w / n
    print(f"{ms:.6f} {quant(rms, 1e7)}:{quant(wm, 1e7)}:{quant(sq, 1e4)}")


def run_maxwell2d() -> np.ndarray:
    nx, ny, pml, steps = 256, 256, 12, 300
    dt = 0.707 / math.sqrt(2.0)
    c0_dt = dt
    cb = np.full((ny, nx), c0_dt, dtype=np.float64)
    cb[:, 148:] = c0_dt / 2.25
    ez = np.zeros((ny, nx), dtype=np.float64)
    hx = np.zeros((ny, nx), dtype=np.float64)
    hy = np.zeros((ny, nx), dtype=np.float64)
    pez_xl = np.zeros((ny - 2, pml - 1), dtype=np.float64)
    pez_xr = np.zeros((ny - 2, pml - 1), dtype=np.float64)
    phy_xl = np.zeros((ny - 2, pml), dtype=np.float64)
    phy_xr = np.zeros((ny - 2, pml), dtype=np.float64)
    pez_yb = np.zeros((pml - 1, nx - 2), dtype=np.float64)
    pez_yt = np.zeros((pml - 1, nx - 2), dtype=np.float64)
    phx_yb = np.zeros((pml, nx - 2), dtype=np.float64)
    phx_yt = np.zeros((pml, nx - 2), dtype=np.float64)

    be_x, ae_x, kei_x, bh_x, ah_x, khi_x = cpml_coeffs(nx, pml, 1.0, dt, 1.0)
    be_y, ae_y, kei_y, bh_y, ah_y, khi_y = cpml_coeffs(ny, pml, 1.0, dt, 1.0)
    dkh_xl = khi_x[:pml] - 1.0
    dkh_xr = khi_x[nx - 1 - pml:nx - 1] - 1.0
    dke_xl = kei_x[1:pml] - 1.0
    dke_xr = kei_x[nx - pml:nx - 1] - 1.0
    dkh_yb = (khi_y[:pml] - 1.0)[:, None]
    dkh_yt = (khi_y[ny - 1 - pml:ny - 1] - 1.0)[:, None]
    dke_yb = (kei_y[1:pml] - 1.0)[:, None]
    dke_yt = (kei_y[ny - pml:ny - 1] - 1.0)[:, None]
    bh_yb, ah_yb = bh_y[:pml, None], ah_y[:pml, None]
    bh_yt, ah_yt = bh_y[ny - 1 - pml:ny - 1, None], ah_y[ny - 1 - pml:ny - 1, None]
    be_yb, ae_yb = be_y[1:pml, None], ae_y[1:pml, None]
    be_yt, ae_yt = be_y[ny - pml:ny - 1, None], ae_y[ny - pml:ny - 1, None]

    for s in range(steps):
        dez_y = ez[1:, 1:-1] - ez[:-1, 1:-1]
        phx_yb[:] = bh_yb * phx_yb + ah_yb * dez_y[:pml]
        phx_yt[:] = bh_yt * phx_yt + ah_yt * dez_y[ny - 1 - pml:]
        hx[:-1, 1:-1] -= c0_dt * dez_y
        hx[:pml, 1:-1] -= c0_dt * (dkh_yb * dez_y[:pml] + phx_yb)
        hx[ny - 1 - pml:ny - 1, 1:-1] -= c0_dt * (dkh_yt * dez_y[ny - 1 - pml:] + phx_yt)

        dez_x = ez[1:-1, 1:] - ez[1:-1, :-1]
        phy_xl[:] = bh_x[:pml] * phy_xl + ah_x[:pml] * dez_x[:, :pml]
        phy_xr[:] = bh_x[nx - 1 - pml:nx - 1] * phy_xr + ah_x[nx - 1 - pml:nx - 1] * dez_x[:, nx - 1 - pml:]
        hy[1:-1, :-1] += c0_dt * dez_x
        hy[1:-1, :pml] += c0_dt * (dkh_xl * dez_x[:, :pml] + phy_xl)
        hy[1:-1, nx - 1 - pml:nx - 1] += c0_dt * (dkh_xr * dez_x[:, nx - 1 - pml:] + phy_xr)

        dhy_x = hy[1:-1, 1:-1] - hy[1:-1, :-2]
        dhx_y = hx[1:-1, 1:-1] - hx[:-2, 1:-1]
        pez_xl[:] = be_x[1:pml] * pez_xl + ae_x[1:pml] * dhy_x[:, :pml - 1]
        pez_xr[:] = be_x[nx - pml:nx - 1] * pez_xr + ae_x[nx - pml:nx - 1] * dhy_x[:, nx - pml - 1:]
        pez_yb[:] = be_yb * pez_yb + ae_yb * dhx_y[:pml - 1]
        pez_yt[:] = be_yt * pez_yt + ae_yt * dhx_y[ny - pml - 1:]
        ez[1:-1, 1:-1] += cb[1:-1, 1:-1] * (dhy_x - dhx_y)
        ez[1:-1, 1:pml] += cb[1:-1, 1:pml] * (dke_xl * dhy_x[:, :pml - 1] + pez_xl)
        ez[1:-1, nx - pml:nx - 1] += cb[1:-1, nx - pml:nx - 1] * (dke_xr * dhy_x[:, nx - pml - 1:] + pez_xr)
        ez[1:pml, 1:-1] -= cb[1:pml, 1:-1] * (dke_yb * dhx_y[:pml - 1] + pez_yb)
        ez[ny - pml:ny - 1, 1:-1] -= cb[ny - pml:ny - 1, 1:-1] * (dke_yt * dhx_y[ny - pml - 1:] + pez_yt)

        ez[128, 96] += ricker(1.0, 20.0, 0.08, (s + 1) * dt)
    return ez


def run_maxwell3d() -> np.ndarray:
    nx, ny, nz, steps = 48, 48, 48, 100
    dt = 0.55 / math.sqrt(3.0)
    ie = np.ones((nz, ny, nx), dtype=np.float64)
    ie[16:32, 16:32, 28:40] = 1.0 / 2.25
    ex = np.zeros((nz, ny, nx), dtype=np.float64)
    ey = np.zeros((nz, ny, nx), dtype=np.float64)
    ez = np.zeros((nz, ny, nx), dtype=np.float64)
    hx = np.zeros((nz, ny, nx), dtype=np.float64)
    hy = np.zeros((nz, ny, nx), dtype=np.float64)
    hz = np.zeros((nz, ny, nx), dtype=np.float64)

    for s in range(steps):
        hx[:-1, :-1, 1:-1] += -dt * (ez[:-1, 1:, 1:-1] - ez[:-1, :-1, 1:-1]) + dt * (ey[1:, :-1, 1:-1] - ey[:-1, :-1, 1:-1])
        hy[:-1, 1:-1, :-1] += -dt * (ex[1:, 1:-1, :-1] - ex[:-1, 1:-1, :-1]) + dt * (ez[:-1, 1:-1, 1:] - ez[:-1, 1:-1, :-1])
        hz[1:-1, :-1, :-1] += -dt * (ey[1:-1, :-1, 1:] - ey[1:-1, :-1, :-1]) + dt * (ex[1:-1, 1:, :-1] - ex[1:-1, :-1, :-1])

        ex[1:-1, 1:-1, :-1] += ie[1:-1, 1:-1, :-1] * (dt * (hz[1:-1, 1:-1, :-1] - hz[1:-1, :-2, :-1]) - dt * (hy[1:-1, 1:-1, :-1] - hy[:-2, 1:-1, :-1]))
        ey[1:-1, :-1, 1:-1] += ie[1:-1, :-1, 1:-1] * (dt * (hx[1:-1, :-1, 1:-1] - hx[:-2, :-1, 1:-1]) - dt * (hz[1:-1, :-1, 1:-1] - hz[1:-1, :-1, :-2]))
        ez[:-1, 1:-1, 1:-1] += ie[:-1, 1:-1, 1:-1] * (dt * (hy[:-1, 1:-1, 1:-1] - hy[:-1, 1:-1, :-2]) - dt * (hx[:-1, 1:-1, 1:-1] - hx[:-1, :-2, 1:-1]))
        ez[24, 24, 18] += ricker(1.0, 10.0, 0.1, (s + 1) * dt)
    return ez


def run_acoustic2d() -> np.ndarray:
    nx, ny, pml, steps = 256, 256, 12, 300
    dt = 0.65 / (1.5 * math.sqrt(2.0))
    c = np.ones((ny, nx), dtype=np.float64)
    rho = np.ones((ny, nx), dtype=np.float64)
    c[:, 148:] = 1.5
    rho[:, 148:] = 2.0
    kdt = rho * c * c * dt
    bx = np.empty((ny, nx), dtype=np.float64)
    bx[:, :-1] = dt / (0.5 * (rho[:, :-1] + rho[:, 1:]))
    bx[:, -1] = dt / rho[:, -1]
    by = np.empty((ny, nx), dtype=np.float64)
    by[:-1, :] = dt / (0.5 * (rho[:-1, :] + rho[1:, :]))
    by[-1, :] = dt / rho[-1, :]

    p = np.zeros((ny, nx), dtype=np.float64)
    vx = np.zeros((ny, nx), dtype=np.float64)
    vy = np.zeros((ny, nx), dtype=np.float64)
    pp_xl = np.zeros((ny - 2, pml - 1), dtype=np.float64)
    pp_xr = np.zeros((ny - 2, pml - 1), dtype=np.float64)
    pvx_xl = np.zeros((ny - 2, pml), dtype=np.float64)
    pvx_xr = np.zeros((ny - 2, pml), dtype=np.float64)
    pp_yb = np.zeros((pml - 1, nx - 2), dtype=np.float64)
    pp_yt = np.zeros((pml - 1, nx - 2), dtype=np.float64)
    pvy_yb = np.zeros((pml, nx - 2), dtype=np.float64)
    pvy_yt = np.zeros((pml, nx - 2), dtype=np.float64)

    be_x, ae_x, kei_x, bh_x, ah_x, khi_x = cpml_coeffs(nx, pml, 1.0, dt, 1.5)
    be_y, ae_y, kei_y, bh_y, ah_y, khi_y = cpml_coeffs(ny, pml, 1.0, dt, 1.5)
    dkh_xl = khi_x[:pml] - 1.0
    dkh_xr = khi_x[nx - 1 - pml:nx - 1] - 1.0
    dke_xl = kei_x[1:pml] - 1.0
    dke_xr = kei_x[nx - pml:nx - 1] - 1.0
    dkh_yb = (khi_y[:pml] - 1.0)[:, None]
    dkh_yt = (khi_y[ny - 1 - pml:ny - 1] - 1.0)[:, None]
    dke_yb = (kei_y[1:pml] - 1.0)[:, None]
    dke_yt = (kei_y[ny - pml:ny - 1] - 1.0)[:, None]
    bh_yb, ah_yb = bh_y[:pml, None], ah_y[:pml, None]
    bh_yt, ah_yt = bh_y[ny - 1 - pml:ny - 1, None], ah_y[ny - 1 - pml:ny - 1, None]
    be_yb, ae_yb = be_y[1:pml, None], ae_y[1:pml, None]
    be_yt, ae_yt = be_y[ny - pml:ny - 1, None], ae_y[ny - pml:ny - 1, None]

    for s in range(steps):
        dp_x = p[1:-1, 1:] - p[1:-1, :-1]
        pvx_xl[:] = bh_x[:pml] * pvx_xl + ah_x[:pml] * dp_x[:, :pml]
        pvx_xr[:] = bh_x[nx - 1 - pml:nx - 1] * pvx_xr + ah_x[nx - 1 - pml:nx - 1] * dp_x[:, nx - 1 - pml:]
        vx[1:-1, :-1] -= bx[1:-1, :-1] * dp_x
        vx[1:-1, :pml] -= bx[1:-1, :pml] * (dkh_xl * dp_x[:, :pml] + pvx_xl)
        vx[1:-1, nx - 1 - pml:nx - 1] -= bx[1:-1, nx - 1 - pml:nx - 1] * (dkh_xr * dp_x[:, nx - 1 - pml:] + pvx_xr)

        dp_y = p[1:, 1:-1] - p[:-1, 1:-1]
        pvy_yb[:] = bh_yb * pvy_yb + ah_yb * dp_y[:pml]
        pvy_yt[:] = bh_yt * pvy_yt + ah_yt * dp_y[ny - 1 - pml:]
        vy[:-1, 1:-1] -= by[:-1, 1:-1] * dp_y
        vy[:pml, 1:-1] -= by[:pml, 1:-1] * (dkh_yb * dp_y[:pml] + pvy_yb)
        vy[ny - 1 - pml:ny - 1, 1:-1] -= by[ny - 1 - pml:ny - 1, 1:-1] * (dkh_yt * dp_y[ny - 1 - pml:] + pvy_yt)

        dvx_x = vx[1:-1, 1:-1] - vx[1:-1, :-2]
        dvy_y = vy[1:-1, 1:-1] - vy[:-2, 1:-1]
        pp_xl[:] = be_x[1:pml] * pp_xl + ae_x[1:pml] * dvx_x[:, :pml - 1]
        pp_xr[:] = be_x[nx - pml:nx - 1] * pp_xr + ae_x[nx - pml:nx - 1] * dvx_x[:, nx - pml - 1:]
        pp_yb[:] = be_yb * pp_yb + ae_yb * dvy_y[:pml - 1]
        pp_yt[:] = be_yt * pp_yt + ae_yt * dvy_y[ny - pml - 1:]
        p[1:-1, 1:-1] -= kdt[1:-1, 1:-1] * (dvx_x + dvy_y)
        p[1:-1, 1:pml] -= kdt[1:-1, 1:pml] * (dke_xl * dvx_x[:, :pml - 1] + pp_xl)
        p[1:-1, nx - pml:nx - 1] -= kdt[1:-1, nx - pml:nx - 1] * (dke_xr * dvx_x[:, nx - pml - 1:] + pp_xr)
        p[1:pml, 1:-1] -= kdt[1:pml, 1:-1] * (dke_yb * dvy_y[:pml - 1] + pp_yb)
        p[ny - pml:ny - 1, 1:-1] -= kdt[ny - pml:ny - 1, 1:-1] * (dke_yt * dvy_y[ny - pml - 1:] + pp_yt)

        p[128, 96] += ricker(1.0, 20.0, 0.08, (s + 1) * dt)
    return p


def main() -> None:
    if len(sys.argv) < 2 or sys.argv[1] not in ("maxwell2d", "maxwell3d", "acoustic2d"):
        sys.stderr.write("usage: baseline.py <maxwell2d|maxwell3d|acoustic2d>\n")
        sys.exit(2)
    fn = {"maxwell2d": run_maxwell2d, "maxwell3d": run_maxwell3d, "acoustic2d": run_acoustic2d}[sys.argv[1]]
    fn()
    t0 = time.perf_counter_ns()
    res = fn()
    ms = (time.perf_counter_ns() - t0) * 1e-6
    print_result(ms, res)


if __name__ == "__main__":
    main()
