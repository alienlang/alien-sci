"""Probability-space reference; NumPy accelerates the dense HMM only."""
import concurrent.futures
import math
import sys


def quant(x):
    return int(x * 100000.0)


def hmm():
    import numpy as np

    def table(n, emission):
        i, j = np.arange(32)[:, None], np.arange(n)[None, :]
        w = 1 + (i * 17 + j * 13) % 31 + ((i % 8 == j) * 100 if emission else (i == j) * 200)
        return w / w.sum(axis=1, keepdims=True)

    a, e = table(32, False), table(8, True)
    la, le = np.log(a), np.log(e)
    t = 50000
    y = (np.arange(t)*7 + np.arange(t)//13) % 8
    alpha, w = np.empty((t, 32)), np.zeros((t, 32), dtype=np.uint8)
    alpha[0] = e[:, y[0]] / 32
    z = alpha[0].sum()
    alpha[0] /= z
    ll, score = math.log(z), le[:, y[0]] - math.log(32)
    idx = np.arange(32)
    for i in range(1, t):
        v = alpha[i-1] @ a * e[:, y[i]]
        z = v.sum()
        alpha[i] = v / z
        ll += math.log(z)
        s = score[:, None] + la
        old = s.argmax(axis=0)
        score = s[old, idx] + le[:, y[i]]
        w[i] = old
    best = int(score.argmax())
    vs, gamma = score[best], 0.0
    beta, path = np.ones(32), [0] * t
    for i in range(t-1, -1, -1):
        path[i], best = best, w[i, best]
        if i % 127 == 0:
            g = alpha[i] * beta
            gamma += g[i % 32] / g.sum()
        if i:
            beta = a @ (e[:, y[i]] * beta)
            beta /= beta.sum()
    ph = 0
    for j in path:
        ph = (131 * ph + int(j)) % 1000000007
    return f"{quant(ll)}:{quant(vs)}:{quant(gamma)}:{ph}"


def positions(mask):
    while mask:
        bit = mask & -mask
        yield bit
        mask ^= bit


def spread(i, mask):
    return sum(bit for j, bit in enumerate(positions(mask)) if i & (1 << j))


def pack(i, mask):
    return sum(1 << j for j, bit in enumerate(positions(mask)) if i & bit)


def family(i, pos, value):
    c, e = 1 << i, 1 << pos
    p = c >> 1 if i else 0
    q = c >> 3 if i % 4 == 3 else 0
    mask = (c | p | q) & ~e
    out = []
    for j in range(1 << mask.bit_count()):
        s = spread(j, mask) | (e if value else 0)
        k = bool(s & p) + 2 * bool(s & q)
        z = (4 + (i * 11 + k * 7) % 25) / 32.0
        out.append(z if s & c else 1.0 - z)
    return mask, out


def bn():
    total, mass = 0.0, 0.0
    for qi in range(200):
        x, pos, v = qi % 20, (7*qi+13) % 20, (qi//3) % 2
        fs = [family(i, pos, v) for i in range(20)]
        for j in range(20):
            if j in (x, pos):
                continue
            bit = 1 << j
            bucket, left, mask = [], [], 0
            for f, a in fs:
                if f & bit:
                    bucket.append((f, a))
                    mask |= f
                else:
                    left.append((f, a))
            mask &= ~bit
            out = []
            for i in range(1 << mask.bit_count()):
                s = spread(i, mask)
                out.append(math.prod(a[pack(s, f)] for f, a in bucket) +
                           math.prod(a[pack(s | bit, f)] for f, a in bucket))
            fs = left + [(mask, out)]
        a = math.prod(v[0] for f, v in fs)
        b = math.prod(v[int(bool(f))] for f, v in fs)
        total += b/(a+b)
        mass += math.log(a+b)
    return f"{quant(total)}:{quant(mass)}"


GAMMA = 0x9E3779B97F4A7C15
MASK = (1 << 64)-1


def mix(z):
    z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & MASK
    z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & MASK
    return z ^ (z >> 31)


def density(q):
    g = [(0.45 * ((q[j-1] if j else 0.0) + (q[j+1] if j < 9 else 0.0)) -
          (1.2025 if 0 < j < 9 else 1.0) * q[j]) / 0.7975 for j in range(10)]
    return sum((0.5*x)*v for x, v in zip(q, g)), g


def kinetic(a):
    return sum((0.5*p)*p for p in a)


def chain(cid):
    state = mix((713 + GAMMA*(cid+1)) & MASK)

    def unit():
        nonlocal state
        state = (state + GAMMA) & MASK
        return 1.0 - (mix(state) >> 11) / 9007199254740992.0

    x = [float(cid-1)] * 10
    lp, g = density(x)
    yes, draws = 0, []
    for i in range(5200):
        v = [math.sqrt(-2.0*math.log(unit()))*math.cos(6.283185307179586*unit()) for _ in range(10)]
        q = x
        p = [z + (0.5*0.29)*gg for z, gg in zip(v, g)]
        for k in range(5):
            q = [a + 0.29*b for a, b in zip(q, p)]
            next_lp, grad = density(q)
            eps = 0.5*0.29 if k == 4 else 0.29
            p = [z + eps*gg for z, gg in zip(p, grad)]
        delta = (next_lp-lp) + (kinetic(v)-kinetic(p))
        u = unit()
        if delta >= 0 or math.log(u) < delta:
            yes += i >= 200
            x, lp, g = q, next_lp, grad
        if i >= 200:
            draws.extend(x)
    return f"{yes}:{quant(sum((1+i%10)*x for i, x in enumerate(draws)))}"


def main(work):
    if work == "hmm":
        return hmm()
    if work == "bn":
        return bn()
    if work == "hmc1":
        return "HMC:" + ":".join(map(chain, range(4)))
    if work == "hmc4":
        with concurrent.futures.ProcessPoolExecutor(4) as pool:
            return "HMC:" + ":".join(pool.map(chain, range(4)))
    raise ValueError(work)


if __name__ == "__main__":
    print("CHECK", main(sys.argv[1]))
