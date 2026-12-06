"""Python benchmark baseline, using only the standard library."""
from pathlib import Path
import sys
from time import perf_counter_ns

N = 1000
W = N + 1
WORDS = (N + 59) // 60
MASK = (1 << 60) - 1
INIT = 2166136261
NEG = -1000000


def mix(h, value):
    return ((h ^ value) * 16777619) & 0xFFFFFFFF


def smith(q, r, h, trace):
    m, ins, dele = [0] * W, [NEG] * W, [NEG] * W
    peak = hi = hj = 0
    hs = 1
    for i, ch in enumerate(q, 1):
        u0, u1, u2 = 0, NEG, NEG
        l0, l1, l2 = u0, u1, u2
        p = i * W
        for j, target in enumerate(r, 1):
            md, v = (1, u0) if u0 >= u1 and u0 >= u2 else (2, u1) if u1 >= u2 else (3, u2)
            u0, u1, u2 = m[j], ins[j], dele[j]
            v += 2 if ch == target else -3
            ip, ix, iy = u0 - 5, u1 - 1, u2 - 5
            dp, dx, dy = l0 - 5, l1 - 5, l2 - 1
            isp, l1 = (1, ip) if ip >= ix and ip >= iy else (2, ix) if ix >= iy else (3, iy)
            dsp, l2 = (1, dp) if dp >= dx and dp >= dy else (2, dx) if dx >= dy else (3, dy)
            l0 = v if v > 0 else 0
            trace[p + j] = (md if v > 0 else 0) | (isp << 2) | (dsp << 4)
            m[j], ins[j], dele[j] = l0, l1, l2
            if l0 > peak and l0 >= l1 and l0 >= l2:
                hi, hj, hs, peak = i, j, 1, l0
            elif l1 > peak and l1 >= l2:
                hi, hj, hs, peak = i, j, 2, l1
            elif l2 > peak:
                hi, hj, hs, peak = i, j, 3, l2
    h = mix(mix(mix(h, peak), hi), hj)
    cols = count = op = 0
    while parent := (trace[hi * W + hj] >> (2 * (hs - 1))) & 3:
        hi -= hs != 3
        hj -= hs != 2
        c = 73 if hs == 2 else 68 if hs == 3 else 61 if q[hi] == r[hj] else 88
        if count and c != op:
            h, count = mix(mix(h, count), op), 0
        count += 1
        cols += 1
        op, hs = c, parent
    if count:
        h = mix(mix(h, count), op)
    return mix(mix(mix(h, hi), hj), cols)


def myers(q, r, h):
    eq = [[0] * WORDS for _ in range(256)]
    for i, c in enumerate(q):
        eq[c][i // 60] |= 1 << (i % 60)
    pv, mv = [MASK] * WORDS, [0] * WORDS
    dist = N
    top = [59] * (WORDS - 1) + [(N - 1) % 60]
    for c in r:
        hin = 1
        for b, pat in enumerate(eq[c]):
            p, m = pv[b], mv[b]
            xv, eh = pat | m, pat | (hin < 0)
            xh = (((eh & p) + p) ^ p) | eh
            hp, hm = m | ~(xh | p), p & xh
            bit = top[b]
            hout = ((hp >> bit) & 1) - ((hm >> bit) & 1)
            hp, hm = (hp << 1) | (hin > 0), (hm << 1) | (hin < 0)
            pv[b], mv[b] = (hm | ~(xv | hp)) & MASK, hp & xv
            hin = hout
        dist += hin
    return mix(mix(h, dist), N)


CODES = {ord(c): i for i, c in enumerate("ACGT")}
CODES.update({ord(c): i for i, c in enumerate("acgt")})


def sketch(s, h):
    f = r = front = tail = run = 0
    prev = -1
    keys, positions = [0] * 10, [0] * 10
    for j, ch in enumerate(s):
        c = CODES.get(ch, -1)
        if c < 0:
            f = r = front = tail = run = 0
            prev = -1
            continue
        f, r = ((f << 2) | c) & 0x3FFFFFFF, (r >> 2) | ((3 - c) << 28)
        run += 1
        if run < 15:
            continue
        p, flip = j - 14, r < f
        k = r if flip else f
        if front < tail and (positions[front % 10] >> 1) <= p - 10:
            front += 1
        while front < tail and keys[(tail - 1) % 10] > k:
            tail -= 1
        keys[tail % 10], positions[tail % 10] = k, p * 2 + flip
        tail += 1
        win = positions[front % 10]
        if run >= 24 and win >> 1 != prev:
            prev = win >> 1
            h = mix(mix(mix(h, prev), keys[front % 10]), win & 1)
    return h


def fastq(data):
    p, h = 0, INIT
    for _ in range(10000):
        e = data.index(b'\n', p)
        se = data.index(b'\n', e + 1)
        qe = data.index(b'\n', se + 3)
        header, s, q = data[p + 1:e], data[e + 1:se], data[se + 3:qe]
        if (data[p] != 64 or not header or header[0] <= 32
                or min(header) < 32 or max(header) > 126 or data[se + 1:se + 3] != b"+\n"
                or len(s) != N or len(q) != N or not s.isalpha() or min(q) < 33 or max(q) > 126):
            raise ValueError("bad FASTQ fixture")
        h = sketch(s, mix(mix(mix(mix(h, len(header)), N), q[0]), q[-1]))
        p = qe + 1
    if p != len(data):
        raise ValueError("FASTQ fixture has trailing bytes")
    return h


def main(root):
    pairs = (root / "pairs.bin").read_bytes()
    reads = (root / "reads.fq").read_bytes()
    if len(pairs) != 4000000:
        raise ValueError("incorrect pair fixture size")
    trace = bytearray(W * W)
    a = b = INIT
    s = perf_counter_ns()
    for i in range(0, 400000, 2000):
        a = smith(pairs[i:i + N], pairs[i + N:i + 2000], a, trace)
    t = perf_counter_ns()
    for i in range(0, len(pairs), 2000):
        b = myers(pairs[i:i + N], pairs[i + N:i + 2000], b)
    u = perf_counter_ns()
    c = fastq(reads)
    v = perf_counter_ns()
    print(t - s, u - t, v - u, a, b, c)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
