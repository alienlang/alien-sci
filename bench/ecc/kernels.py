"""Scalar ECC benchmark kernels, also rendered to four native baseline sources.

The renderer intentionally supports only this checked subset. Arrays are contiguous:
B is u8, I is i32, and F is binary64. The same loop order and tie breaks are
used by C, Rust, Go, JavaScript and Python.
"""
from array import array

B, I, F = bytearray, array, array


def bvec(n, x):
    return bytearray([x]) * n


def ivec(n, x):
    return array('i', [x]) * n


def fvec(n, x):
    return array('d', [x]) * n


def mul(ex: B, lg: B, a: int, b: int) -> int:
    if a == 0 or b == 0:
        return 0
    return ex[lg[a] + lg[b]]


def divide(ex: B, lg: B, a: int, b: int) -> int:
    if a == 0:
        return 0
    return ex[255 + lg[a] - lg[b]]


def word_at(ex: B, lg: B, word: B, x: int) -> int:
    z: int = 0
    for j in range(255):
        z = word[j] ^ mul(ex, lg, z, x)
    return z


def rs_frame(data: B, salt: int, checksum: int) -> int:
    ex: B = bvec(510, 0)
    lg: B = bvec(256, 0)
    x: int = 1
    for i in range(255):
        ex[i] = x
        ex[i + 255] = x
        lg[x] = i
        x = x << 1
        if x >= 256:
            x = x ^ 285
    gen: B = bvec(33, 0)
    gen[0] = 1
    for i in range(32):
        for j in range(i + 1, 0, -1):
            gen[j] = gen[j - 1] ^ mul(ex, lg, gen[j], ex[i])
        gen[0] = mul(ex, lg, gen[0], ex[i])
    word: B = bvec(255, 0)
    for i in range(223):
        word[i] = data[i]
    for i in range(223):
        x = word[i]
        if x != 0:
            for j in range(1, 33):
                word[i + j] = word[i + j] ^ mul(ex, lg, x, gen[32 - j])
        word[i] = data[i]
    for i in range(16):
        x = (salt + 73 * i) % 255
        word[x] = word[x] ^ (1 + (91 * (i + 1)) % 255)
    ex2: B = bvec(510, 0)
    lg2: B = bvec(256, 0)
    x = 1
    for i in range(255):
        ex2[i] = x
        ex2[i + 255] = x
        lg2[x] = i
        x = x << 1
        if x >= 256:
            x = x ^ 285
    syn: B = bvec(32, 0)
    for i in range(32):
        syn[i] = word_at(ex2, lg2, word, ex2[i])
    c: B = bvec(33, 0)
    b: B = bvec(33, 0)
    tmp: B = bvec(33, 0)
    c[0] = 1
    b[0] = 1
    degree: int = 0
    bdeg: int = 0
    last: int = 1
    shift: int = 1
    for i in range(32):
        delta: int = syn[i]
        for j in range(1, degree + 1):
            delta = delta ^ mul(ex2, lg2, c[j], syn[i - j])
        if delta == 0:
            shift = shift + 1
        else:
            grow: bool = 2 * degree <= i
            if grow:
                for j in range(degree + 1):
                    tmp[j] = c[j]
            q: int = divide(ex2, lg2, delta, last)
            for j in range(bdeg + 1):
                c[j + shift] = c[j + shift] ^ mul(ex2, lg2, q, b[j])
            if grow:
                bdeg = degree
                for j in range(bdeg + 1):
                    b[j] = tmp[j]
                degree = i + 1 - degree
                last = delta
                shift = 1
            else:
                shift = shift + 1
    if degree != 16:
        return -1
    omega: B = bvec(16, 0)
    for i in range(16):
        for j in range(i + 1):
            omega[i] = omega[i] ^ mul(ex2, lg2, c[j], syn[i - j])
    roots: int = 0
    for i in range(255):
        exponent: int = 254 - i
        z: int = ex2[255 - exponent]
        p: int = 0
        for j in range(16, -1, -1):
            p = c[j] ^ mul(ex2, lg2, p, z)
        if p == 0:
            roots = roots + 1
            slope: int = 0
            z2: int = mul(ex2, lg2, z, z)
            for j in range(15, 0, -2):
                slope = c[j] ^ mul(ex2, lg2, slope, z2)
            if slope == 0:
                return -1
            w: int = 0
            for j in range(15, -1, -1):
                w = omega[j] ^ mul(ex2, lg2, w, z)
            word[i] = word[i] ^ divide(ex2, lg2, mul(ex2, lg2, w, ex2[exponent]), slope)
    if roots != 16:
        return -1
    for i in range(32):
        if word_at(ex2, lg2, word, ex2[i]) != 0:
            return -1
    for i in range(223):
        checksum = (checksum * 127 + word[i]) & 16777215
    return checksum


def clip(x: float) -> float:
    if x < -50.0:
        return -50.0
    if x > 50.0:
        return 50.0
    return x


def ldpc_frame(channel: F, cols: I, checksum: int) -> int:
    post: F = fvec(1024, 0.0)
    down: F = fvec(3072, 0.0)
    up: F = fvec(3072, 0.0)
    bits: B = bvec(1024, 0)
    for j in range(1024):
        post[j] = clip(channel[j])
    for it in range(9):
        for j in range(1024):
            if post[j] < 0.0:
                bits[j] = 1
            else:
                bits[j] = 0
        passed: int = 1
        for base in range(0, 3072, 6):
            acc: int = 0
            for j in range(base, base + 6):
                acc = acc ^ bits[cols[j]]
            if acc != 0:
                passed = 0
                break
        if passed == 1 or it == 8:
            for j in range(1024):
                checksum = (checksum * 127 + bits[j]) & 16777215
            return (checksum * 127 + 2 * it + passed) & 16777215
        for j in range(3072):
            up[j] = clip(post[cols[j]] - down[j])
        for base in range(0, 3072, 6):
            first: float = 51.0
            second: float = 51.0
            at_min: int = -1
            neg: bool = False
            for j in range(base, base + 6):
                x: float = up[j]
                if x < 0.0:
                    neg = not neg
                    x = -x
                if x < first:
                    second = first
                    first = x
                    at_min = j
                elif x < second:
                    second = x
            for j in range(base, base + 6):
                v: float = first
                if j == at_min:
                    v = second
                v = v - 0.125
                if v < 0.0:
                    v = 0.0
                v = v * 0.75
                if (up[j] < 0.0) != neg:
                    v = -v
                down[j] = v
        for j in range(1024):
            post[j] = clip(channel[j])
        for j in range(3072):
            k: int = cols[j]
            post[k] = post[k] + down[j]
    return -1


def parity(x: int) -> int:
    a: int = x ^ (x >> 8)
    b: int = a ^ (a >> 4)
    c: int = b ^ (b >> 2)
    return (c ^ (c >> 1)) & 1


def branch(metrics: F, labels: B, slot: int, reg: int, base: float) -> float:
    if base == -1.0e300:
        return base
    return base + metrics[slot + labels[reg]]


def viterbi_frame(llr: F, checksum: int) -> int:
    labels: B = bvec(128, 0)
    for i in range(128):
        labels[i] = parity(i & 121) | (parity(i & 91) << 1)
    metrics: F = fvec(1048, 0.0)
    for step in range(262):
        for p in range(4):
            a: float = llr[2*step]
            b: float = llr[2*step + 1]
            if (a < 0.0) == ((p & 1) != 0):
                a = 0.0
            elif a < 0.0:
                a = a * 2.0
            else:
                a = a * -2.0
            if (b < 0.0) == ((p & 2) != 0):
                b = 0.0
            elif b < 0.0:
                b = b * 2.0
            else:
                b = b * -2.0
            metrics[4*step + p] = a + b
    v: F = fvec(16832, -1.0e300)
    v[0] = 0.0
    for step in range(262):
        src: int = step * 64
        dst: int = src + 64
        best: float = -1.0e300
        for j in range(64):
            a: float = branch(metrics, labels, step * 4, j, v[src + (j >> 1)])
            b: float = branch(metrics, labels, step * 4, j + 64, v[src + 32 + (j >> 1)])
            if a < b:
                a = b
            v[dst + j] = a
            if best < a:
                best = a
        if best != 0.0:
            for j in range(dst, dst + 64):
                if v[j] != -1.0e300:
                    v[j] = v[j] - best
    bits: B = bvec(256, 0)
    state: int = 0
    for step in range(261, -1, -1):
        src: int = step * 64
        lo: int = state >> 1
        hi: int = lo + 32
        a: float = branch(metrics, labels, step * 4, state, v[src + lo])
        b: float = branch(metrics, labels, step * 4, state + 64, v[src + hi])
        if step < 256:
            bits[step] = state & 1
        state = lo
        if a < b:
            state = hi
    for j in range(256):
        checksum = (checksum * 127 + bits[j]) & 16777215
    return checksum
