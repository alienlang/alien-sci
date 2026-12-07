"""Scalar reference kernels for the point-cloud comparison arms.

Annotations describe input/output contiguous slabs. The four native/JIT arms
are emitted from these same loops; NumPy supplies the Python arm's storage.
"""
from math import cos, isfinite, sin, sqrt

F = W = I = J = K = L = memoryview


def fail() -> None:
    raise RuntimeError('pcloud benchmark kernel failed')


def hash32(h: int, q: int) -> int:
    return ((h ^ q) * 16777619) & 4294967295


def checksum(a: F, n: int) -> int:
    h: int = 2166136261
    for i in range(n):
        x: float = a[i]
        if not isfinite(x) or abs(x) > 1000000.0:
            fail()
        q: int = int(abs(x) * 1048576.0 + 0.5)
        h = hash32(h, -q if x < 0.0 else q)
    return h


def cloud_check(p: F, n: int) -> None:
    for j in range(3*n):
        if not isfinite(p[j]) or abs(p[j]) > 1.0e100:
            fail()


def order(p: F, axis: int, a: int, b: int) -> bool:
    x: float = p[3*a+axis]
    y: float = p[3*b+axis]
    return x < y or (x == y and a < b)


def is_left(p: F, axis: int, a: int, pivot: int, split: float) -> bool:
    if pivot < 0:
        return p[3*a+axis] < split
    return order(p, axis, a, pivot)


def count_left(p: F, axis: int, v: I, lo: int, hi: int, pivot: int, split: float) -> int:
    count: int = 0
    near: int = -1
    for i in range(lo, hi):
        pos: int = v[i]
        if is_left(p, axis, pos, pivot, split):
            count += 1
        else:
            if pivot < 0 and (near < 0 or order(p, axis, pos, near)):
                near = pos
    return count*16777216 + near+1


def swap(v: J, a: int, b: int) -> None:
    if a != b:
        x: int = v[a]
        v[a] = v[b]
        v[b] = x


def partition(p: F, axis: int, v: J, lo: int, cut: int, hi: int, pivot: int, split: float) -> None:
    i: int = lo
    j: int = cut
    while i < cut and j < hi:
        if is_left(p, axis, v[i], pivot, split):
            i += 1
        else:
            if is_left(p, axis, v[j], pivot, split):
                swap(v, i, j)
                i += 1
            j += 1


def sift(p: F, axis: int, v: J, lo: int, n: int, first: int) -> None:
    i: int = first
    while 2*i+1 < n:
        j: int = 2*i+1
        if j+1 < n and order(p, axis, v[lo+j], v[lo+j+1]):
            j += 1
        if not order(p, axis, v[lo+i], v[lo+j]):
            return
        swap(v, lo+i, lo+j)
        i = j


def heap_sort(p: F, axis: int, v: J, lo: int, n: int) -> None:
    i: int = n//2-1
    while i >= 0:
        sift(p, axis, v, lo, n, i)
        i -= 1
    end: int = n-1
    while end > 0:
        swap(v, lo, lo+end)
        sift(p, axis, v, lo, end, 0)
        end -= 1


def median_select(p: F, axis: int, v: J, low: int, high: int, mid: int) -> None:
    lo: int = low
    hi: int = high
    fuel: int = 24
    while hi-lo > 1:
        if fuel == 0:
            heap_sort(p, axis, v, lo, hi-lo)
            return
        last: int = hi-1
        center: int = lo+(hi-lo)//2
        pivot: int = v[center]
        swap(v, center, last)
        j: int = lo+count_left(p, axis, v, lo, last, pivot, 0.0)//16777216
        partition(p, axis, v, lo, j, last, pivot, 0.0)
        swap(v, j, last)
        if mid < j:
            hi = j
        else:
            if mid > j:
                lo = j+1
            else:
                return
        fuel -= 1


def build_span(p: F, v: J, lo: int, hi: int) -> None:
    n: int = hi-lo
    if n <= 1:
        return
    ax: float = 1.0e100
    ay: float = 1.0e100
    az: float = 1.0e100
    bx: float = -1.0e100
    by: float = -1.0e100
    bz: float = -1.0e100
    for i in range(lo, hi):
        at: int = 3*v[i]
        x: float = p[at]
        y: float = p[at+1]
        z: float = p[at+2]
        ax = x if x < ax else ax
        ay = y if y < ay else ay
        az = z if z < az else az
        bx = x if x > bx else bx
        by = y if y > by else by
        bz = z if z > bz else bz
    axis: int = 0
    low: float = ax
    high: float = bx
    if not (bx-ax >= by-ay and bx-ax >= bz-az):
        axis = 1 if by-ay >= bz-az else 2
        low = ay if axis == 1 else az
        high = by if axis == 1 else bz
    left: int = n//2
    pos: int = lo+left
    if low != high:
        split: float = low+0.5*(high-low)
        info: int = count_left(p, axis, v, lo, hi, -1, split)
        span: int = info//16777216
        near: int = info%16777216-1
        j: int = lo+span
        bound: int = (n-1)//8
        if span >= bound and j < hi and hi-j-1 >= bound:
            partition(p, axis, v, lo, j, hi, -1, split)
            left = span
            pos = j
            while pos < hi and v[pos] != near:
                pos += 1
        else:
            median_select(p, axis, v, lo, hi, pos)
    point: int = v[pos]
    swap(v, pos, lo+left)
    swap(v, lo, lo+left)
    v[lo] = point+16777216*left+281474976710656*axis
    cut: int = lo+1+left
    build_span(p, v, lo+1, cut)
    build_span(p, v, cut, hi)


def build(p: F, nodes: J, inv: L, n: int) -> None:
    cloud_check(p, n)
    for i in range(n):
        nodes[i] = i
    build_span(p, nodes, 0, n)
    for i in range(n):
        inv[nodes[i]%16777216] = i


def verify(p: F, v: I, inv: K, lo: int, hi: int, n: int,
           ax: float, ay: float, az: float, bx: float, by: float, bz: float) -> None:
    if lo == hi:
        return
    m: int = v[lo]
    idx: int = m%16777216
    left: int = (m//16777216)%16777216
    axis: int = m//281474976710656
    rest: int = hi-lo-1
    cap: int = rest//8
    if m < 0 or axis >= 3 or idx >= n or left < cap or left > rest-cap or inv[idx] != lo:
        fail()
    x: float = p[3*idx]
    y: float = p[3*idx+1]
    z: float = p[3*idx+2]
    if not (x >= ax and x <= bx and y >= ay and y <= by and z >= az and z <= bz):
        fail()
    cut: int = lo+1+left
    verify(p, v, inv, lo+1, cut, n, ax, ay, az, x if axis == 0 else bx, y if axis == 1 else by, z if axis == 2 else bz)
    verify(p, v, inv, cut, hi, n, x if axis == 0 else ax, y if axis == 1 else ay, z if axis == 2 else az, bx, by, bz)


def dist2(p: F, j: int, x: float, y: float, z: float) -> float:
    a: float = x-p[j]
    b: float = y-p[j+1]
    c: float = z-p[j+2]
    return (a*a+b*b)+c*c


def tiny_dist2(p: F, j: int, x: float, y: float, z: float) -> float:
    a: float = (x-p[j])*4.149515568880993e180
    b: float = (y-p[j+1])*4.149515568880993e180
    c: float = (z-p[j+2])*4.149515568880993e180
    return (a*a+b*b)+c*c


def prefer(p: F, x: float, y: float, z: float, d: float, idx: int, old: float, oi: float) -> bool:
    if d < 1.0e-300 and old < 1.0e-300:
        a: float = tiny_dist2(p,3*idx,x,y,z)
        b: float = tiny_dist2(p,3*int(oi),x,y,z)
        return a < b or (a == b and float(idx) < oi)
    return d < old or (d == old and float(idx) < oi)


def insert(p: F, x: float, y: float, z: float, h: W, base: int, last: int, d: float, idx: int) -> None:
    if not prefer(p,x,y,z,d,idx,h[last],h[last+1]):
        return
    i: int = last
    while i > base and prefer(p,x,y,z,d,idx,h[i-2],h[i-1]):
        h[i] = h[i-2]
        h[i+1] = h[i-1]
        i -= 2
    h[i] = d
    h[i+1] = float(idx)


def prunable(plane2: float, best: float) -> bool:
    return plane2 > best and (best >= 1.0e-300 or plane2 >= 2.0e-300)


def search(p: F, v: I, lo: int, hi: int, x: float, y: float, z: float, h: W, base: int, last: int) -> None:
    if lo == hi:
        return
    m: int = v[lo]
    idx: int = m%16777216
    axis: int = m//281474976710656
    start: int = lo+1
    cut: int = start+(m//16777216)%16777216
    delta: float = (x if axis == 0 else (y if axis == 1 else z))-p[3*idx+axis]
    insert(p, x, y, z, h, base, last, dist2(p, 3*idx, x, y, z), idx)
    if delta < 0.0:
        search(p, v, start, cut, x, y, z, h, base, last)
        if not prunable(delta*delta,h[last]):
            search(p, v, cut, hi, x, y, z, h, base, last)
    else:
        search(p, v, cut, hi, x, y, z, h, base, last)
        if not prunable(delta*delta,h[last]):
            search(p, v, start, cut, x, y, z, h, base, last)


def batch(p: F, v: I, inv: K, n: int, q: F, nq: int, k: int, h: W) -> None:
    cloud_check(q, nq)
    cloud_check(p, n)
    verify(p, v, inv, 0, n, n, -1.0e100,-1.0e100,-1.0e100,1.0e100,1.0e100,1.0e100)
    for i in range(nq*2*k):
        h[i] = 1.0e202
    for i in range(nq):
        j: int = i*3
        base: int = i*2*k
        search(p, v, 0, n, q[j], q[j+1], q[j+2], h, base, base+2*k-2)


def kd(p: F, q: F, nodes: J, inv: L, h: W, n: int, nq: int) -> None:
    build(p, nodes, inv, n)
    batch(p, nodes, inv, n, q, nq, 8, h)


def dot(a: float, b: float, c: float, x: float, y: float, z: float) -> float:
    return (a*x+b*y)+c*z


def rot(a: F, j: int, x: float, y: float, z: float) -> float:
    return dot(a[j], a[j+1], a[j+2], x, y, z)


def pose_check(a: F) -> None:
    for i in range(3):
        for j in range(i+1):
            expect: float = 1.0 if i == j else 0.0
            if not (abs(rot(a,3*i,a[3*j],a[3*j+1],a[3*j+2])-expect) < 1.0e-12):
                fail()
        if not isfinite(a[i+9]) or abs(a[i+9]) > 1.0e100:
            fail()
    det: float = rot(a,0,a[4]*a[8]-a[5]*a[7],a[5]*a[6]-a[3]*a[8],a[3]*a[7]-a[4]*a[6])
    if not (abs(det-1.0) < 1.0e-12):
        fail()


def transform(p: F, n: int, pose: F, moved: W) -> None:
    for i in range(n):
        j: int = 3*i
        for k in range(3):
            x: float = rot(pose,3*k,p[j],p[j+1],p[j+2])+pose[9+k]
            if not isfinite(x) or abs(x) > 1.0e100:
                fail()
            moved[j+k] = x


def max3(x: float, y: float, z: float) -> float:
    a: float = abs(x)
    b: float = abs(y)
    c: float = abs(z)
    m: float = a if a > b else b
    return m if m > c else c


def length3(x: float, y: float, z: float) -> float:
    d: float = dot(x,y,z,x,y,z)
    if d > 1.0e-300:
        return sqrt(d)
    s: float = max3(x,y,z)
    if s == 0.0:
        return 0.0
    a: float = x/s
    b: float = y/s
    c: float = z/s
    return s*sqrt((a*a+b*b)+c*c)


def plane_metrics(p: F, q: F, ns: F, h: F, n: int, m: W, frame: W) -> float:
    mass: float = 0.0
    error: float = 0.0
    cx: float = 0.0
    cy: float = 0.0
    cz: float = 0.0
    count: int = 0
    for i in range(n):
        m[2*i] = 0.0
        if h[2*i] <= 0.30*0.30:
            k: int = 3*int(h[2*i+1])
            j: int = 3*i
            x: float = p[j]
            y: float = p[j+1]
            z: float = p[j+2]
            e: float = dot(ns[k],ns[k+1],ns[k+2],q[k]-x,q[k+1]-y,q[k+2]-z)
            w: float = 1.0 if abs(e) < 0.015 else 0.015/abs(e)
            m[2*i] = w
            m[2*i+1] = e
            mass += w
            u: float = w/mass
            cx += u*(x-cx)
            cy += u*(y-cy)
            cz += u*(z-cz)
            error += w*(e*e)
            count += 1
    if count < 6:
        fail()
    frame[0] = cx
    frame[1] = cy
    frame[2] = cz
    frame[3] = mass
    return sqrt(error/mass)


def plane_radius(p: F, n: int, m: F, frame: F) -> float:
    size: float = 0.0
    for i in range(n):
        w: float = m[2*i]
        if w != 0.0:
            j: int = 3*i
            size += w*length3(p[j]-frame[0],p[j+1]-frame[1],p[j+2]-frame[2])
    radius: float = size/frame[3]
    return radius if radius > 1.0e-300 else 1.0e-300


def plane_system(p: F, ns: F, h: F, n: int, m: F, frame: F, radius: float, g: W, row: W) -> None:
    for i in range(42):
        g[i] = 0.0
    for i in range(n):
        w: float = m[2*i]
        if w != 0.0:
            k: int = 3*int(h[2*i+1])
            j: int = 3*i
            x: float = (p[j]-frame[0])/radius
            y: float = (p[j+1]-frame[1])/radius
            z: float = (p[j+2]-frame[2])/radius
            nx: float = ns[k]
            ny: float = ns[k+1]
            nz: float = ns[k+2]
            row[0] = y*nz-z*ny
            row[1] = z*nx-x*nz
            row[2] = x*ny-y*nx
            row[3] = nx
            row[4] = ny
            row[5] = nz
            row[6] = m[2*i+1]
            for a in range(6):
                for b in range(7):
                    g[7*a+b] += (w*row[a])*row[b]


def solve(g: W, u: W) -> None:
    size: float = 0.0
    for i in range(6):
        d: float = abs(g[8*i])
        size = d if d > size else size
    for j in range(6):
        b: int = j
        best: float = 0.0
        for i in range(j,6):
            d: float = abs(g[7*i+j])
            if d > best:
                best = d
                b = i
        if not (best > 1.0e-14*size):
            fail()
        if b != j:
            for i in range(j,7):
                x: float = g[7*j+i]
                g[7*j+i] = g[7*b+i]
                g[7*b+i] = x
        for i in range(j+1,6):
            s: float = g[7*i+j]/g[8*j]
            for k in range(j+1,7):
                g[7*i+k] -= s*g[7*j+k]
    i0: int = 5
    while i0 >= 0:
        e: float = g[7*i0+6]
        for j in range(i0+1,6):
            e -= g[7*i0+j]*u[j]
        u[i0] = e/g[8*i0]
        if not isfinite(u[i0]):
            fail()
        i0 -= 1


def twist(u: F, a: W) -> None:
    x: float = u[0]
    y: float = u[1]
    z: float = u[2]
    th2: float = dot(x,y,z,x,y,z)
    if not (th2 < 1.0e12):
        fail()
    th: float = sqrt(th2)
    q: float = 0.5-th2/48.0 if th < 1.0e-4 else sin(th*0.5)/th
    b: float = 2.0*(q*q)
    c: float = 1.0/6.0-th2/120.0 if th < 1.0e-3 else (1.0-sin(th)/th)/th2
    w: float = cos(th*0.5)
    qx: float = q*x
    qy: float = q*y
    qz: float = q*z
    s: float = 2.0/(dot(w,qx,qy,w,qx,qy)+qz*qz)
    xx: float = s*(qx*qx)
    yy: float = s*(qy*qy)
    zz: float = s*(qz*qz)
    xy: float = s*(qx*qy)
    xz: float = s*(qx*qz)
    yz: float = s*(qy*qz)
    wx: float = s*(w*qx)
    wy: float = s*(w*qy)
    wz: float = s*(w*qz)
    a[0] = 1.0-(yy+zz)
    a[1] = xy-wz
    a[2] = xz+wy
    a[3] = xy+wz
    a[4] = 1.0-(xx+zz)
    a[5] = yz-wx
    a[6] = xz-wy
    a[7] = yz+wx
    a[8] = 1.0-(xx+yy)
    kx: float = y*u[5]-z*u[4]
    ky: float = z*u[3]-x*u[5]
    kz: float = x*u[4]-y*u[3]
    a[9] = (u[3]+b*kx)+c*(y*kz-z*ky)
    a[10] = (u[4]+b*ky)+c*(z*kx-x*kz)
    a[11] = (u[5]+b*kz)+c*(x*ky-y*kx)


def register_cloud(p: F, q: F, ns: F, n: int, v: J, inv: L, h: W, moved: W, pose: W,
             g: W, row: W, u: W, delta: W, composed: W, metrics: W, frame: W) -> None:
    cloud_check(p,n)
    cloud_check(q,n)
    for i in range(n):
        j: int = 3*i
        if not (abs(dot(ns[j],ns[j+1],ns[j+2],ns[j],ns[j+1],ns[j+2])-1.0) < 1.0e-8):
            fail()
    for k in range(12):
        pose[k] = 1.0 if k == 0 or k == 4 or k == 8 else 0.0
    pose_check(pose)
    build(q,v,inv,n)
    for i in range(21):
        transform(p,n,pose,moved)
        batch(q,v,inv,n,moved,n,1,h)
        rms: float = plane_metrics(moved,q,ns,h,n,metrics,frame)
        if not isfinite(rms):
            fail()
        if i < 20:
            r: float = plane_radius(moved,n,metrics,frame)
            plane_system(moved,ns,h,n,metrics,frame,r,g,row)
            solve(g,u)
            u[0] /= r
            u[1] /= r
            u[2] /= r
            twist(u,delta)
            delta[9] -= dot(delta[0]-1.0,delta[1],delta[2],frame[0],frame[1],frame[2])
            delta[10] -= dot(delta[3],delta[4]-1.0,delta[5],frame[0],frame[1],frame[2])
            delta[11] -= dot(delta[6],delta[7],delta[8]-1.0,frame[0],frame[1],frame[2])
            pose_check(delta)
            for j in range(3):
                for k in range(3):
                    composed[3*j+k] = rot(delta,3*j,pose[k],pose[k+3],pose[k+6])
                composed[j+9] = rot(delta,3*j,pose[9],pose[10],pose[11])+delta[j+9]
            for j in range(12):
                pose[j] = composed[j]
            pose_check(pose)
        else:
            pose[12] = rms


def jac3(a: W) -> None:
    scale: float = 0.0
    for i in range(9):
        x: float = abs(a[i])
        scale = x if x > scale else scale
    for i in range(9):
        a[i] = 0.0 if scale == 0.0 else a[i]/scale
        a[i+9] = 1.0 if i%4 == 0 else 0.0
    for sweep in range(24):
        changed: bool = False
        for i in range(2):
            for j in range(i+1,3):
                x: float = a[3*i+j]
                if abs(x) >= 1.0e-17:
                    changed = True
                    d: float = 0.5*(a[4*j]-a[4*i])
                    tan: float = (-x if d < 0.0 else x)/(abs(d)+sqrt(d*d+x*x))
                    c: float = 1.0/sqrt(1.0+tan*tan)
                    s: float = c*tan
                    a[4*i] -= tan*x
                    a[4*j] += tan*x
                    a[3*i+j] = 0.0
                    a[3*j+i] = 0.0
                    for k in range(3):
                        m: int = 3*k+i
                        n: int = 3*k+j
                        v: float = a[9+m]
                        w: float = a[9+n]
                        a[9+m] = c*v-s*w
                        a[9+n] = s*v+c*w
                        if k != i and k != j:
                            u: float = a[m]
                            w0: float = a[n]
                            a[m] = c*u-s*w0
                            a[n] = s*u+c*w0
                            a[3*i+k] = a[m]
                            a[3*j+k] = a[n]
        if not changed:
            return


def pca(p: F, h: F, k: int, row: int, a: W, out: W) -> None:
    sx: float = 0.0
    sy: float = 0.0
    sz: float = 0.0
    base: int = 2*k*row
    anchor: int = 3*int(h[base+1])
    for i in range(k):
        j: int = 3*int(h[base+2*i+1])
        sx += p[j]-p[anchor]
        sy += p[j+1]-p[anchor+1]
        sz += p[j+2]-p[anchor+2]
    sx = p[anchor]+sx/float(k)
    sy = p[anchor+1]+sy/float(k)
    sz = p[anchor+2]+sz/float(k)
    span: float = 0.0
    for i in range(k):
        j: int = 3*int(h[base+2*i+1])
        d0: float = max3(p[j]-sx,p[j+1]-sy,p[j+2]-sz)
        span = d0 if d0 > span else span
    if span == 0.0:
        span = 1.0
    for i in range(9):
        a[i] = 0.0
    for i in range(k):
        j: int = 3*int(h[base+2*i+1])
        x: float = (p[j]-sx)/span
        y: float = (p[j+1]-sy)/span
        z: float = (p[j+2]-sz)/span
        a[0] += x*x
        a[1] += x*y
        a[2] += x*z
        a[4] += y*y
        a[5] += y*z
        a[8] += z*z
    a[3] = a[1]
    a[6] = a[2]
    a[7] = a[5]
    jac3(a)
    best: int = 0
    for i in range(1,3):
        if a[4*i] < a[4*best]:
            best = i
    lo: float = a[4*best]
    x0: float = a[4*((best+1)%3)]
    y0: float = a[4*((best+2)%3)]
    mid: float = x0 if x0 < y0 else y0
    total: float = (a[0]+a[4])+a[8]
    if not (total > 0.0 and mid-lo > 1.0e-14*total):
        fail()
    x1: float = a[9+best]
    y1: float = a[12+best]
    z1: float = a[15+best]
    mx: float = abs(x1)
    my: float = abs(y1)
    mz: float = abs(z1)
    d: float = x1 if mx >= my and mx >= mz else (y1 if my >= mz else z1)
    s: float = abs(d)
    a0: float = x1/s
    a1: float = y1/s
    a2: float = z1/s
    length: float = s*sqrt((a0*a0+a1*a1)+a2*a2)
    fac: float = (-1.0 if d < 0.0 else 1.0)/length
    j0: int = 4*row
    out[j0] = fac*x1
    out[j0+1] = fac*y1
    out[j0+2] = fac*z1
    out[j0+3] = 0.0 if lo < 0.0 else lo/total


def normal(p: F, n: int, v: J, inv: L, h: W, a: W, out: W) -> None:
    build(p,v,inv,n)
    batch(p,v,inv,n,p,n,16,h)
    for i in range(n):
        pca(p,h,16,i,a,out)
