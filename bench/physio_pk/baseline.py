"""NumPy binary64 baselines; independent models are batched, time is not."""
import sys
from time import perf_counter_ns

import numpy as np


def quant(x):
    return np.floor(x * 10000.0 + 0.5).astype(np.int64)


def pk():
    i = np.arange(2000)
    v1, v2 = 6 + .05 * (i % 31), 12 + .1 * (i % 37)
    cl, q = .9 + .025 * (i % 19), 1.6 + .03 * (i % 23)
    k, u, v = cl / v1, q / v1, q / v2
    scale = np.maximum(k, np.maximum(u, v))
    x, u, v = k/scale, u/scale, v/scale
    y = x + u - v
    r = np.sqrt(u)*np.sqrt(v)
    d2 = 2*r
    gap = np.sqrt(y*y + d2*d2)
    ar = .5*(x+u+v+gap)
    a, b = scale*ar, k*(v/ar)
    small = (d2/gap)*(r/(gap+np.abs(y)))
    w, w2 = np.where(y < 0, small, 1-small), np.where(y < 0, 1-small, small)
    a, b, w, w2, v1 = [x[:, None] for x in (a, b, w, w2, v1)]
    out = np.zeros((2000, 64))
    time = .25 * np.arange(64)
    for z, dose in enumerate([10, 12, 9, 11]):
        t = time[16*z:] - 4*z
        out[:, 16*z:] += dose/v1 * (w*np.exp(-a*t) + w2*np.exp(-b*t))
    above = out >= .7
    e = (np.minimum(out, .7)/np.maximum(out, .7))**2
    return int(quant(out + np.where(above, 1/(1+e), e/(1+e))).sum())


def wind():
    rows = np.arange(500)
    rd, c, rp = 1.8+.002*(rows%65), .75+.005*(rows%57), .15+.002*(rows%17)
    j = np.arange(512)
    flow = .07 + np.maximum(0, 128 - np.abs(j - 128))/128
    d = np.expm1(-(1/512/c)/rd)
    p = np.zeros(500)
    for q in flow:
        p += d*(p-rd*q)
    p /= -np.expm1(-(1/c)/rd)
    avg = carry = 0.0
    sum0 = 0
    for q in flow:
        add = q/512-carry
        next0 = avg+add
        carry = (next0-avg)-add
        avg = next0
        sum0 += quant(p+rp*q).sum()
        p += d*(p-rd*q)
    return int(sum0 + quant(p+rp*flow[0]).sum() + quant((rp+rd)*avg).sum())


def trap(x):
    return np.divide(x, -np.expm1(-x), out=np.ones_like(x), where=x != 0)


def gate(x, a, b):
    k = a+b
    return x-np.expm1(-.005*k)*(a/k-x)


def half(v, m, h, n):
    return (gate(m, trap(.1*(v+40)), 4*np.exp((-65-v)/18)),
            gate(h, .07*np.exp(.05*(-65-v)), 1/(1+np.exp(.1*(-35-v)))),
            gate(n, .1*trap(.1*(v+55)), .125*np.exp(.0125*(-65-v))))


def hh():
    stimulus = .5*np.arange(40, dtype=np.float64)
    v, m, h, n = [np.full(40, x) for x in
                  (-64.99637933119206, .052955086813008125, .5959941247398638, .31773239976086576)]
    checksum = quant(v+100).sum()
    for _ in range(4000):
        m, h, n = half(v, m, h, n)
        na, n2 = 120*h*(m*(m*m)), n*n
        k = 36*n2*n2
        ion = (na*(v-50)+k*(v+77)) + .3*(v+54.387)
        vn = v + (stimulus-ion)/(100+.5*(na+k+.3))
        m, h, n = half(vn, m, h, n)
        checksum += quant(vn+100).sum() + 10000000*np.count_nonzero((v < 0) & (vn >= 0))
        v = vn
    return int(checksum)


if __name__ == "__main__":
    job, r, w = sys.argv[1:]
    fn = {"pk": pk, "wind": wind, "hh": hh}[job]
    reps, warm = int(r), int(w)
    if reps < 1 or warm < 0:
        sys.exit(2)
    for _ in range(warm):
        fn()
    start = perf_counter_ns()
    for _ in range(reps):
        sum0 = fn()
    print(f"WORKLOAD {job} MS {(perf_counter_ns()-start)/1e6/reps:.9f} CHECKSUM {sum0}")
