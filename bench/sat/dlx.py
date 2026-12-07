"""Packed-slab Algorithm X for comparison with the other bench/sat entrants."""
from array import array
import sys
from time import perf_counter_ns

L, R, U, D, C, ROW, S = range(7)


def solve(p, c, off, cols):
    a = array('i', [0]) * ((c + len(cols) + 1) * 7)
    for i in range(c + 1):
        base = i * 7
        a[base + L] = p if i == 0 else i - 1 if i <= p else i
        a[base + R] = i + 1 if i < p else 0 if i == p else i
        a[base + U] = a[base + D] = i
    x = c + 1
    for row in range(len(off) - 1):
        start, stop = off[row], off[row + 1]
        width = stop - start
        for j in range(width):
            base = x * 7
            h = cols[start + j] + 1
            u = a[h * 7 + U]
            a[base + L] = x - 1 if j else x + width - 1
            a[base + R] = x - j if j == width - 1 else x + 1
            a[base + U], a[base + D], a[base + C], a[base + ROW] = u, h, h, row
            a[u * 7 + D] = a[h * 7 + U] = x
            a[h * 7 + S] += 1
            x += 1

    def cover(h):
        h0 = h * 7
        l, r = a[h0 + L], a[h0 + R]
        a[l * 7 + R], a[r * 7 + L] = r, l
        i = a[h0 + D]
        while i != h:
            j = a[i * 7 + R]
            while j != i:
                k = j * 7
                u, d, col = a[k + U], a[k + D], a[k + C]
                a[u * 7 + D], a[d * 7 + U] = d, u
                a[col * 7 + S] -= 1
                j = a[k + R]
            i = a[i * 7 + D]

    def uncover(h):
        h0 = h * 7
        i = a[h0 + U]
        while i != h:
            j = a[i * 7 + L]
            while j != i:
                k = j * 7
                u, d, col = a[k + U], a[k + D], a[k + C]
                a[u * 7 + D] = a[d * 7 + U] = j
                a[col * 7 + S] += 1
                j = a[k + L]
            i = a[i * 7 + U]
        a[a[h0 + L] * 7 + R] = a[a[h0 + R] * 7 + L] = h

    def search():
        col = a[R]
        if not col:
            return 1
        h = a[col * 7 + R]
        size = a[col * 7 + S]
        while h and size:
            cur = a[h * 7 + S]
            if cur < size:
                col, size = h, cur
            h = a[h * 7 + R]
        if not size:
            return 0
        cover(col)
        total = 0
        row = a[col * 7 + D]
        while row != col:
            j = a[row * 7 + R]
            while j != row:
                cover(a[j * 7 + C])
                j = a[j * 7 + R]
            total += search()
            j = a[row * 7 + L]
            while j != row:
                uncover(a[j * 7 + C])
                j = a[j * 7 + L]
            row = a[row * 7 + D]
        uncover(col)
        return total

    return search()


def main(path):
    with open(path, 'rb') as f:
        words = iter(map(int, f.read().split()))
    qs = []
    for _ in range(next(words)):
        p, c, rows, used = (next(words) for _ in range(4))
        off, cols = array('i', [0]), array('i')
        for _ in range(rows):
            cols.extend(next(words) for _ in range(next(words)))
            off.append(len(cols))
        if len(cols) != used:
            raise ValueError('invalid DLX fixture')
        qs.append((p, c, off, cols))
    start = perf_counter_ns()
    answers = [solve(*q) for q in qs]
    print(perf_counter_ns() - start)
    print(*answers)


if __name__ == '__main__':
    main(sys.argv[1])
