"""Dense cone projection ADMM reference; timing includes factorization, excludes parsing."""
import sys
from time import perf_counter_ns

import numpy as np


def fixture(path):
    with open(path, encoding="ascii") as stream:
        n, m, ne, nl, nc, count, *soc = map(int, stream.readline().split())
        p, q, a, b = (np.fromstring(stream.readline(), sep=" ") for _ in range(4))
    if len(soc) != nc or ne + nl + sum(soc) != m:
        raise ValueError("invalid cone partition")
    starts = list(np.cumsum([ne + nl] + soc[:-1]))
    return p.reshape(n, n), q, a.reshape(m, n), b, ne, nl, list(zip(starts, soc)), count


def solve(p, q, a, b, ne, nl, soc):
    """Fixed rho=1 and relaxation 1.6; zero initial x, s and z."""
    inv = np.linalg.solve(p + a.T @ a + np.eye(len(q)) * 1e-8, np.eye(len(q)))
    x = np.zeros_like(q)
    slack = np.zeros_like(b)
    dual = np.zeros_like(b)
    for it in range(20000):
        x = inv @ (a.T @ (b - slack - dual) - q + 1e-8 * x)
        ax = a @ x
        trial = 1.6 * ax - 0.6 * (b - slack) - b + dual
        slack = -trial
        slack[:ne] = 0.0
        slack[ne : ne + nl] = np.maximum(slack[ne : ne + nl], 0.0)
        for off, width in soc:
            block = slack[off : off + width]
            h = block[0]
            d = np.linalg.norm(block[1:])
            if d <= -h:
                block[:] = 0.0
            elif d > h:
                v = 0.5 * (d + h)
                block[0] = v
                block[1:] *= v / d
        dual = trial + slack
        if (it + 1) % 5 == 0:
            px = p @ x
            stationarity = px + q + a.T @ dual
            residual = max(np.max(np.abs(ax + slack - b)), np.max(np.abs(stationarity)),
                           abs(x @ (px + q) + b @ dual), abs(slack @ dual))
            if residual <= 2e-10:
                return 0.5 * (x @ px) + q @ x, x
    raise RuntimeError("ADMM did not meet the KKT tolerance")


def fingerprint(result):
    obj, x = result
    return ":".join(str(int(y + (-0.5 if y < 0 else 0.5))) for y in np.r_[obj, x] * 1e7)


def main(path):
    *problem, count = fixture(path)
    solve(*problem)
    start = perf_counter_ns()
    results = [solve(*problem) for _ in range(count)]
    elapsed = perf_counter_ns() - start
    keys = {fingerprint(r) for r in results}
    if len(keys) != 1:
        raise RuntimeError("nondeterministic quantized solution")
    print(f"{elapsed / 1e6:.9f} {keys.pop()}")


if __name__ == "__main__":
    main(sys.argv[1])
