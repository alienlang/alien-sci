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

for fn,n in [(rectangle_case,64),(cloud_case,192)]:
    print(fn.__name__)
    s = ''.join(signs(fn(i)) for i in range(n))
    for j in range(0,len(s),64): print(s[j:j+64])
