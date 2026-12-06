"""CPython comparison kernel for the lane fixture in scene.aln."""
from math import cos, sin, sqrt

N, LANES, STEPS, DT = 500, 124, 500, 1 / 60


class Body:
    __slots__ = ('x', 'y', 'a', 'vx', 'vy', 'w', 'hx', 'hy', 'movable')

    def __init__(self, x, y, hx, hy, movable=False, w=0.0):
        self.x, self.y, self.hx, self.hy = x, y, hx, hy
        self.movable, self.w = movable, w
        self.a = self.vx = self.vy = 0.0


def scene():
    bs = [Body(992, -.5, 1000, .5), Body(992, 900.5, 1000, .5),
          Body(-8.5, 450, .5, 450), Body(1992.5, 450, .5, 450)]
    for i in range(LANES):
        x = 8 + 16 * i
        bs.extend((Body(x, .5 + .3 * (i % 7), .5, .5, True),
                   Body(x + 3, 400, .7, .45, True, .5 + .125 * (i % 9)),
                   Body(x + 6, 90, .5, .5), Body(x + 6, 80, .5, .5, True)))
    return bs


def broadphase(bs):
    bounds = []
    for i, p in enumerate(bs):
        x, y = p.hx, p.hy
        if p.w:
            c, s = abs(cos(p.a)), abs(sin(p.a))
            x, y = c * x + s * y, s * x + c * y
        bounds.append((p.x - x, i, p.x + x, p.y - y, p.y + y))
    bounds.sort()
    ids = []
    for i, (_, a, hi, low_y, high_y) in enumerate(bounds):
        j = i + 1
        while j < N and bounds[j][0] <= hi:
            _, b, _, lo, up = bounds[j]
            if not (low_y > up or lo > high_y) and (bs[a].movable or bs[b].movable):
                other = b if a == 0 else a if b == 0 else -1
                if other < 4 or (other - 4) % 4 != 0:
                    raise ValueError('unexpected contact')
                ids.append(other)
            j += 1
    return ids


def joints(bs, position):
    for i in range(LANES):
        a, p = bs[6 + 4 * i], bs[7 + 4 * i]
        x, y = p.x - a.x, p.y - a.y
        if i % 2 == 0:
            d = sqrt(x * x + y * y)
            nx, ny = x / d, y / d
            e = .5 * (d - 10) if position else nx * p.vx + ny * p.vy
            if position:
                p.x -= nx * e
                p.y -= ny * e
            else:
                p.vx -= nx * e
                p.vy -= ny * e
        elif position:
            p.x -= .5 * x
            p.y -= .5 * (y + 10)
        else:
            p.vx = p.vy = 0.0


def step(bs, cache):
    for b in bs:
        if b.movable:
            b.vy += -10 * DT
    ids = broadphase(bs)
    impulses = [0.0] * N
    for i in ids:
        impulses[i] = cache[i]
        bs[i].vy += impulses[i]
    for _ in range(8):
        for i in ids:
            old = impulses[i]
            impulses[i] = max(0.0, old - bs[i].vy)
            bs[i].vy += impulses[i] - old
        joints(bs, False)
    for b in bs:
        b.x += b.vx * DT
        b.y += b.vy * DT
        b.a += b.w * DT
    for _ in range(4):
        for i in ids:
            p = bs[i]
            p.y += min(.2, max(0.0, -.35 * ((p.y - .5) + .002)))
        joints(bs, True)
    return impulses


def main():
    bs = scene()
    cache = [0.0] * N
    for _ in range(STEPS):
        cache = step(bs, cache)
    h = 0
    for p in bs:
        for x in (p.x, p.y, p.a, p.vx, p.vy, p.w):
            h = (h * 65599 + int(x * 1000000 + (-.5 if x < 0 else .5))) & 0xFFFFFFFF
    print(f'CHECKSUM={h} BODY_COUNT={N} STEPS={STEPS}')


if __name__ == '__main__':
    main()
