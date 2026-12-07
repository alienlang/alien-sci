"""Scalar binary64 reference arm, with NumPy allocation of fixed cell grids."""
from math import sqrt, exp, sin, cos, isfinite
from time import perf_counter
import sys
import numpy as np

Row = list[float]     # length 7, MHD primitive or conserved
State = list[float]   # length 6, position and dimensionless proper velocity
Cx = list[float]      # length 2, real and imaginary
Jet = list[float]     # length 4, complex value and first derivative
Grid = list[Row]      # 401 rows, including space for the extra boundary face


def zero_row() -> Row:
    return [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]


def grid() -> Grid:
    return np.zeros((401, 7), dtype=np.float64).tolist()


def dot(x: float, y: float, z: float, a: float, b: float, c: float) -> float:
    return (x * a + y * b) + z * c


def encode(q: Row) -> Row:
    d: float = q[0]
    e: float = (q[6] + 0.5 * d * dot(q[1], q[2], q[3], q[1], q[2], q[3])) + 0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])
    return [d, d*q[1], d*q[2], d*q[3], q[4], q[5], e]


def decode(q: Row) -> Row:
    d: float = q[0]
    u: float = q[1] / d
    v: float = q[2] / d
    w: float = q[3] / d
    p: float = (q[6] - 0.5 * dot(u, v, w, q[1], q[2], q[3])) - 0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])
    if not (d > 0.0 and p > 0.0 and isfinite(p)):
        fail()
    return [d, u, v, w, q[4], q[5], p]


def fast(q: Row) -> float:
    d: float = sqrt(q[0])
    x: float = 0.75 / d
    y: float = q[4] / d
    z: float = q[5] / d
    aa: float = 2.0 * (q[6] / q[0])
    bt: float = y*y + z*z
    bb: float = x*x + bt
    scale: float = max(aa, bb)
    a: float = aa / scale
    b: float = bb / scale
    diff: float = a - b
    disc: float = sqrt(diff*diff + 4.0*(a*(bt/scale)))
    return max(abs(x), sqrt(scale)*sqrt(0.5*((a+b)+disc)))


def pt(q: Row) -> float:
    return q[6] + 0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])


def flux(q: Row, c: Row, p: float) -> Row:
    u: float = q[1]
    return [c[1], u*c[1] + (p-0.5625), u*c[2]-0.75*q[4], u*c[3]-0.75*q[5],
            u*q[4]-0.75*q[2], u*q[5]-0.75*q[3], u*(c[6]+p)-0.75*dot(u,q[2],q[3],0.75,q[4],q[5])]


def star(q: Row, e: float, p: float, s: float, rm: float, sm: float, ps: float) -> Row:
    u: float = q[1]
    gap: float = s - sm
    d: float = rm / gap
    mg: float = rm * gap
    den: float = mg - 0.5625
    fv: float = 0.0
    fb: float = 1.0
    if den != 0.0 and abs(den) >= 1e-12 * max(abs(mg), 0.5625):
        fv = 0.75 * (sm-u) / den
        fb = 1.0 + rm*(sm-u)/den
    v: float = q[2] - q[4]*fv
    w: float = q[3] - q[5]*fv
    y: float = q[4]*fb
    z: float = q[5]*fb
    es: float = (((s-u)*e-p*u) + ps*sm + 0.75*(dot(u,q[2],q[3],0.75,q[4],q[5])-dot(sm,v,w,0.75,y,z))) / gap
    return [d, sm, v, w, y, z, es]


def inner(l: Row, r: Row, left: bool, a: float, b: float) -> Row:
    sm: float = l[1]
    q: Row = l if left else r
    m: float = a if left else -b
    den: float = a+b
    v: float = ((a*l[2]+b*r[2])+(r[4]-l[4]))/den
    w: float = ((a*l[3]+b*r[3])+(r[5]-l[5]))/den
    y: float = ((a*r[4]+b*l[4])+a*b*(r[2]-l[2]))/den
    z: float = ((a*r[5]+b*l[5])+a*b*(r[3]-l[3]))/den
    e: float = q[6] - m*(dot(sm,q[2],q[3],0.75,q[4],q[5])-dot(sm,v,w,0.75,y,z))
    d: float = q[0]
    return [d, d*sm, d*v, d*w, y, z, e]


def fan_con(q: Row) -> Row:
    d: float = q[0]
    return [d, d*q[1], d*q[2], d*q[3], q[4], q[5], q[6]]


def jump(f: Row, a: Row, q: Row, s: float) -> Row:
    out: Row = zero_row()
    for j in range(7):
        out[j] = f[j] + s*(q[j]-a[j])
    return out


def same_row(a: Row, b: Row) -> bool:
    for j in range(7):
        if a[j] != b[j]:
            return False
    return True


def hlld(l: Row, r: Row) -> Row:
    ul: Row = encode(l)
    p0: float = pt(l)
    p1: float = pt(r)
    if same_row(l, r):
        return flux(l, ul, p0)
    ur: Row = encode(r)
    c: float = max(fast(l), fast(r))
    u: float = l[1]
    v: float = r[1]
    sl: float = min(u, v) - c
    sr: float = max(u, v) + c
    fl: Row = flux(l, ul, p0)
    fr: Row = flux(r, ur, p1)
    if sl >= 0.0:
        return fl
    if sr <= 0.0:
        return fr
    ml: float = l[0] * (sl-u)
    mr: float = r[0] * (sr-v)
    sm: float = ((mr*v-ml*u)+(p0-p1))/(mr-ml)
    ps: float = p0 + ml*(sm-u)
    ql: Row = star(l, ul[6], p0, sl, ml, sm, ps)
    qr: Row = star(r, ur[6], p1, sr, mr, sm, ps)
    if not (ql[0] > 0.0 and qr[0] > 0.0):
        out: Row = zero_row()
        sa: float = sr/(sr-sl)
        sb: float = sl/(sr-sl)
        for j in range(7):
            out[j] = (sa*fl[j]-sb*fr[j])+(sa*sl)*(ur[j]-ul[j])
        return out
    a: float = sqrt(ql[0])
    b: float = sqrt(qr[0])
    left: bool = sm >= 0.0
    si: float = sm-0.75/a if left else sm+0.75/b
    q: Row = fan_con(ql if left else qr)
    f1: Row = jump(fl if left else fr, ul if left else ur, q, sl if left else sr)
    if (left and si >= 0.0) or (not left and si <= 0.0):
        return f1
    return jump(f1, q, inner(ql, qr, left, a, b), si)


def limited(l: float, c: float, r: float, sign: float) -> float:
    a: float = c-l
    b: float = r-c
    if a > 0.0 and b > 0.0:
        return c+sign*min(min(a,b),0.25*(a+b))
    if a < 0.0 and b < 0.0:
        return c+sign*max(max(a,b),0.25*(a+b))
    return c+0.0


def clamp_cell(i: int) -> int:
    if i < 0:
        return 0
    if i >= 400:
        return 399
    return i


def recon(g: Grid, i: int, sign: float) -> Row:
    j: int = clamp_cell(i)
    a: int = clamp_cell(i-1)
    b: int = clamp_cell(i+1)
    q: Row = zero_row()
    for k in range(7):
        q[k] = limited(g[a][k], g[j][k], g[b][k], sign)
    if q[0] <= 0.0 or q[6] <= 0.0:
        return g[j]
    return q


def prepare(u: Grid, out: Grid) -> None:
    for i in range(400):
        out[i] = decode(u[i])


def faces(q: Grid, out: Grid) -> None:
    for i in range(401):
        out[i] = hlld(recon(q, i-1, 1.0), recon(q, i, -1.0))


def brio() -> int:
    u: Grid = grid()
    q: Grid = grid()
    mid: Grid = grid()
    f: Grid = grid()
    l: Row = [1.0,0.0,0.0,0.0,1.0,0.0,1.0]
    r: Row = [0.125,0.0,0.0,0.0,-1.0,0.0,0.1]
    for i in range(400):
        u[i] = encode(l if i < 200 else r)
    lam: float = 0.00025/0.0025
    for _step in range(250):
        prepare(u, q)
        faces(q, f)
        for i in range(400):
            for j in range(7):
                mid[i][j] = u[i][j] + lam*(f[i][j]-f[i+1][j])
        prepare(mid, q)
        faces(q, f)
        for i in range(400):
            for j in range(7):
                e: float = mid[i][j] + lam*(f[i][j]-f[i+1][j])
                u[i][j] = 0.5*u[i][j]+0.5*e
            decode(u[i])
    s: int = 2166136261
    for i in range(400):
        for j in range(7):
            s = hash_value(s, u[i][j])
    return s


def cross(a: float, b: float, y: float, z: float) -> float:
    return a*z-b*y


def vay(s: State) -> State:
    x: float = s[3]
    y: float = s[4]
    z: float = s[5]
    g: float = sqrt(1.0+dot(x,y,z,x,y,z))
    vx: float = x/g
    vy: float = y/g
    vz: float = z/g
    grad: float = 0.015*s[2]
    bx: float = s[0]*(-grad)
    by: float = s[1]*(-grad)
    bz: float = 1.0+grad*s[2]
    ax: float = cross(vy,vz,by,bz)
    ay: float = cross(vz,vx,bz,bx)
    az: float = cross(vx,vy,bx,by)
    k: float = 0.00625
    ax = x+k*(0.012+(0.012+ax))
    ay = y+k*(-0.008+(-0.008+ay))
    az = z+k*(0.005+(0.005+az))
    a: float = k*bx
    b: float = k*by
    c: float = k*bz
    b2: float = dot(a,b,c,a,b,c)
    sigma: float = 0.5*((1.0+dot(ax,ay,az,ax,ay,az))-b2)
    d: float = dot(ax,ay,az,a,b,c)
    det: float = b2+d*d
    root: float = sqrt(sigma*sigma+det)
    g = sqrt(det/(root-sigma) if sigma < 0.0 else root+sigma)
    a = a/g
    b = b/g
    c = c/g
    d = dot(ax,ay,az,a,b,c)
    scale: float = 1.0/(1.0+dot(a,b,c,a,b,c))
    x = scale*((ax+cross(ay,az,b,c))+a*d)
    y = scale*((ay+cross(az,ax,c,a))+b*d)
    z = scale*((az+cross(ax,ay,a,b))+c*d)
    g = 1.0/sqrt(1.0+dot(x,y,z,x,y,z))
    return [s[0]+0.0125*(x*g), s[1]+0.0125*(y*g), s[2]+0.0125*(z*g), x,y,z]


def particle(i: int) -> State:
    return [float(i%17-8)/32.0, float(i%19-9)/32.0, float(i%23-11)/16.0,
            0.2+float(i%31)/32.0, float(i%29-14)/32.0, 0.3+float(i%37)/32.0]


def ensemble() -> int:
    h: int = 2166136261
    for i in range(1000):
        s: State = particle(i)
        for _step in range(500):
            s = vay(s)
        for j in range(6):
            h = hash_value(h, s[j])
    return h


def cdiv(x: float, y: float, a: float, b: float) -> Cx:
    if abs(a) < abs(b):
        r: float = a/b
        u: float = x/b
        v: float = y/b
        s: float = 1.0+r*r
        return [(u*r+v)/s, (v*r-u)/s]
    r0: float = b/a
    u0: float = x/a
    v0: float = y/a
    s0: float = 1.0+r0*r0
    return [(u0+v0*r0)/s0, (v0-u0*r0)/s0]

# N=48 Weideman coefficients, descending Horner order.
COEFF = (
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17,
    4.336469876763116e-17, 2.10357809007448e-17, 7.068313479639792e-20,
    3.859105048166247e-16, 7.253797548522926e-16, -1.8792328220691556e-15,
    -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14,
    2.2154187772000165e-12, 3.4253340904418414e-12, -1.1935451266839411e-11,
    -4.386586767527037e-11, 2.162200234796574e-11, 3.8794220773032034e-10,
    5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07,
    1.949433746724146e-07, -1.9445657790098968e-06, -9.475638240450828e-06,
    -1.905446161911202e-05, 1.7506316371117585e-05, 0.0003078691364088904,
    0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047,
    0.2897998907960481, 0.49225702391399057, 0.7780624191484228,
    1.149220464539778, 1.5913084691178003, 2.0707599716742915,
    2.5370484874446904, 2.9304498956237564, 3.194064589395071,
)


def upper(x: float, y: float) -> Cx:
    d: Cx = cdiv(1.0,0.0,5.825901260487881+y,-x)
    a: float = d[0]
    b: float = d[1]
    u: float = 11.651802520975762*a-1.0
    v: float = 11.651802520975762*b
    p: float = 0.0
    q: float = 0.0
    for i in range(48):
        nr: float = (u*p-v*q)+COEFF[i]
        q = v*p+u*q
        p = nr
    s: float = a*a-b*b
    t: float = 2.0*(a*b)
    wr: float = p*s-q*t
    wi: float = p*t+q*s
    return [-b-3.544907701811032*wi, a+3.544907701811032*wr]


def zeta(x: float, y: float) -> Cx:
    if abs(x) < 8.0 and abs(y) < 0.00390625:
        a: float = upper(x,0.0)[0]
        b: float = 1.772453850905516*exp(-x*x)
        tr: float = (2.0*y)*(x*b)
        ti: float = (-2.0*y)*(1.0+x*a)
        sr: float = a+tr
        si: float = b+ti
        pr: float = a
        pi: float = b
        for n in range(1,11):
            scale: float = (2.0*y)/float(n+1)
            ar: float = scale*(x*ti+y*pr)
            ai: float = scale*(y*pi-x*tr)
            pr = tr
            pi = ti
            tr = ar
            ti = ai
            sr = sr+ar
            si = si+ai
        return [sr,si]
    d: Cx = upper(x,abs(y))
    if y == 0.0:
        return [d[0],1.772453850905516*exp(-x*x)]
    if y < 0.0:
        ex: float = (abs(y)-abs(x))*(abs(y)+abs(x))
        angle: float = -2.0*(x*y)
        amp: float = 3.544907701811032*exp(ex)
        return [d[0]+amp*(-sin(angle)),amp*cos(angle)-d[1]]
    return d


def jet(x: float, y: float) -> Jet:
    z: Cx = zeta(x,y)
    r: float = 1.0+(x*z[0]-y*z[1])
    i: float = x*z[1]+y*z[0]
    return [r,i,z[0]-2.0*(x*r-y*i),z[1]-2.0*(x*i+y*r)]


def root(k: float) -> Cx:
    k2: float = k*k
    a: float = 0.7071067811865475/k
    x: float = sqrt(1.0+3.0*k2)
    y: float = -0.85*k2
    for _step in range(49):
        f: Jet = jet(x*a,y*a)
        r: float = k2+f[0]
        i: float = f[1]
        dx: Cx = cdiv(r,i,a*f[2],a*f[3])
        if y <= 0.0 and abs(r)+abs(i) < 9.0e-14*k2 and abs(dx[0]) < x*2.0e-13:
            if dx[1] == 0.0 or abs(dx[1]) < 1.0e-9*abs(y) or (y < -1.0e-12 and abs(dx[1]) < 1.0e-15):
                return [x,y]
        drift: float = abs(dx[0])+abs(dx[1])
        radius: float = 0.5*x
        s: float = radius/drift if drift > radius else 1.0
        x = x-dx[0]*s
        y = y-dx[1]*s
    fail()
    return [0.0,0.0]


def dispersion() -> int:
    h: int = 2166136261
    for i in range(20000):
        x: float = float(i%257-128)/32.0
        y: float = float((i//257)%47-20)/10.0
        z: Cx = zeta(x,y)
        h = hash_value(hash_value(h,z[0]),z[1])
    for i in range(200):
        w: Cx = root(0.16+float(i)*0.004)
        h = hash_value(hash_value(h,w[0]),w[1])
    return h


def hash_value(h: int, x: float) -> int:
    return ((h ^ int(x*1000000.0+0.25))*16777619) & 0xFFFFFFFF


def fail() -> None:
    raise ArithmeticError("nonphysical benchmark state or unconverged root")


if __name__ == "__main__":
    workload = {"brio": brio, "vay": ensemble, "disp": dispersion}[sys.argv[1]]
    start = perf_counter()
    checksum = workload()
    print(f"{(perf_counter()-start)*1000:.9f} {checksum}")
