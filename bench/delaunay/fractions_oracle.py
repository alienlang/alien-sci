import math
import struct
from fractions import Fraction

MASK = (1 << 32) - 1

def rng(s):
    return (1664525*s + 1013904223) & MASK

def from_bits(n):
    return struct.unpack('<d',struct.pack('<Q',n))[0]

def to_bits(n):
    return struct.unpack('<Q',struct.pack('<d',n))[0]

def coordinate(s):
    a, b = rng(s), rng(rng(s))
    return from_bits((a % 2047) * (1 << 52) + (b % (1 << 20)) * (1 << 32) + a + (b >> 31) * (1 << 63)), b

def cloud_case(i):
    s = i*43231 + 7
    out = []
    for _ in range(8):
        val, s = coordinate(s); out.append(val)
    if i % 11 == 0:
        out[4:6] = out[:2]
    return out

def rectangle_case(i):
    e = [-1070, -600, -330, -66, 0, 170, 500, 1010][i % 8]
    x = math.ldexp(float(i % 5 + 1), e)
    y = math.ldexp(float(i % 11 + 2), e)
    u = math.ldexp(float(i % 5 + 4), e)
    v = math.ldexp(float(i % 11 + 8), e)
    q = i % 4
    ax = x if q == 0 else from_bits(to_bits(x) + (1 if q == 1 else -1))
    return ([x, y, u, y, u, v, ax, v] if q != 3 else [-u, -v, -x, -v, -x, -y, -u, -y])

def signs(coords):
    x,y,u,v,a,b,c,d = map(Fraction, coords)
    orient = (u-x)*(b-y) - (v-y)*(a-x)
    x,y,u,v,a,b = x-c,y-d,u-c,v-d,a-c,b-d
    incircle = (x*x+y*y)*(u*b-v*a) + (u*u+v*v)*(a*y-b*x) + (a*a+b*b)*(x*v-y*u)
    return ''.join(str(1 + (q > 0) - (q < 0)) for q in (orient,incircle))

def near_case(i):
    e = [-1070, -498, -80, 0, 80, 498][i % 6]
    if i % 2:
        # Non-horizontal collinearity, then one rounded binary64 perturbation.
        x = math.ldexp(1.0, e)
        y = math.ldexp(2.0, e)
        u = math.ldexp(3.0, e)
        v = math.ldexp(4.0, e)
        yy = u if i % 7 == 0 else from_bits(to_bits(u) + (1 if i % 4 == 1 else -1))
        return [x, x, y, y, u, yy, v, v]
    # Deliberately use the binary64 values obtained from cos and sin, not ideal unit vectors.
    ids = [(i * 3) % 32, (i * 3 + 5 + i // 6 % 4) % 32, (i * 3 + 17) % 32, (i * 3 + 24) % 32]
    out = [math.ldexp(fn(k * (math.tau / 32)), e) for k in ids for fn in (math.cos, math.sin)]
    if out[-1] and i % 5:
        out[-1] = from_bits(to_bits(out[-1]) + (5 if i % 4 == 0 else -5))
    return out


def main():
    for fn, n in [(rectangle_case, 64), (cloud_case, 192), (near_case, 384)]:
        print(fn.__name__)
        s = ''.join(signs(fn(i)) for i in range(n))
        for j in range(0, len(s), 64):
            print(s[j:j+64])
    print('cos/sin input bits')
    for j in range(32):
        print(*(to_bits(fn(j * (math.tau / 32))) for fn in (math.cos, math.sin)))


if __name__ == '__main__':
    main()
