"""NumPy/LAPACK reference using real DC/companion and native complex AC systems."""
import math
import sys

import numpy as np


def fold(h, v):
    x = float(v) * 1e7
    return (h * 65599 + int(x + math.copysign(0.5, x))) & 0x7FFFFFFF


def conduct(a, p, n, g):
    a[p, p] += g
    if n:
        a[p, n] -= g
        a[n, p] -= g
        a[n, n] += g


def branch(a, p, n, b):
    a[p, b] += 1
    a[b, p] += 1
    if n:
        a[n, b] -= 1
        a[b, n] -= 1


def mesh():
    h = 0
    for _ in range(20):
        a = np.zeros((256, 256))
        rhs = np.zeros(256)
        a[0, 0] = 1
        b = 226
        for y in range(15):
            for j in range(15):
                p = 1 + y * 15 + j
                if j in (0, 14):
                    branch(a, p, 0, b)
                    rhs[b] = j == 14
                    b += 1
                if j:
                    conduct(a, p, p - 1, 0.001)
                if y:
                    conduct(a, p, p - 15, 0.001)
        for v in np.linalg.solve(a, rhs)[1:226]:
            h = fold(h, v)
    return h


def bridge():
    h = 0
    last = old_i = 0.0
    x = np.zeros(9)
    for i in range(1, 401):
        now = 0.01 if i == 400 else i * 0.000025
        g = 2e-5 / (now - last)
        v0 = x[2] - x[3]
        src = 3 * math.sin(math.tau * 100 * now)
        for _ in range(80):
            a = np.zeros((9, 9))
            rhs = np.zeros(9)
            a[0, 0] = 1
            branch(a, 1, 0, 4)
            rhs[1], rhs[4] = -x[4], src - x[1]
            for p, n, b in ((1, 2, 5), (0, 2, 6), (3, 1, 7), (3, 0, 8)):
                z = (x[p] - x[n]) / 0.025852
                gd = 1e-12 * math.exp(z) / 0.025852
                if p:
                    a[p, b], a[b, p] = 1, -gd
                    rhs[p] -= x[b]
                if n:
                    a[n, b], a[b, n] = -1, gd
                    rhs[n] += x[b]
                a[b, b] = 1
                rhs[b] = 1e-12 * math.expm1(z) - x[b]
            v = x[2] - x[3]
            cur = 0.001 * v + g * (v - v0) - old_i
            conduct(a, 2, 3, g + 0.001)
            conduct(a, 2, 0, 1e-7)
            conduct(a, 3, 0, 1e-7)
            rhs[2] -= cur + 1e-7 * x[2]
            rhs[3] += cur - 1e-7 * x[3]
            dx = np.linalg.solve(a, rhs)
            x += dx
            if np.max(np.abs(dx)) < 1e-12:
                break
        else:
            raise ArithmeticError("Newton convergence")
        v = x[2] - x[3]
        old_i = g * (v - v0) - old_i
        last = now
        h = fold(h, v)
    return h


def ladder():
    h = 0
    rhs = np.zeros(25, dtype=np.complex128)
    rhs[13] = 1
    for i in range(1, 1001):
        a = np.zeros((25, 25), dtype=np.complex128)
        a[0, 0] = 1
        w = math.tau * (100 * i)
        branch(a, 1, 0, 13)
        for j in range(1, 13):
            a[j, j] += (0.01 if j == 12 else 0.0001) + 1j * w * 1e-8
            if j > 1:
                b = 12 + j
                branch(a, j - 1, j, b)
                a[b, b] -= 1j * w * 0.001
        v = np.linalg.solve(a, rhs)[12]
        h = fold(fold(h, v.real), v.imag)
    return h


if __name__ == "__main__":
    print("CHECK", {"mesh": mesh, "bridge": bridge, "ladder": ladder}[sys.argv[1]]())
