"""Scalar reference for the three MVG benchmark workloads.

This restricted Python subset is also emitted as native C11, Rust, Go and JS.
Arguments marked Fv are flat f64 arrays. Solvers write into caller-owned buffers.
"""
from math import cos, sin, sqrt

Fv = list[float]
Iv = list[int]
U32 = int


def zeros(n):
    return [0.0] * n


def izeros(n):
    return [0] * n


def lcg(s):
    return (s * 1664525 + 1013904223) & 0xFFFFFFFF


def sample_index(s, n):
    return (s * n) >> 32


def dot(a: Fv, i: int, b: Fv, j: int, n: int) -> float:
    s: float = 0.0
    for k in range(n):
        s = s + a[i+k] * b[j+k]
    return s


def copy(a: Fv, i: int, b: Fv, j: int, n: int) -> None:
    for k in range(n):
        b[j+k] = a[i+k]


def mm3(a: Fv, b: Fv, o: Fv) -> None:
    for i in range(3):
        for j in range(3):
            o[3*i+j] = (a[3*i]*b[j] + a[3*i+1]*b[3+j]) + a[3*i+2]*b[6+j]


def cross(a: Fv, u: int, v: int, o: Fv, w: int) -> None:
    o[w] = a[u+1]*a[v+2] - a[u+2]*a[v+1]
    o[w+1] = a[u+2]*a[v] - a[u]*a[v+2]
    o[w+2] = a[u]*a[v+1] - a[u+1]*a[v]


def inv3(a: Fv, o: Fv) -> bool:
    s: Fv = zeros(9)
    cross(a, 3, 6, s, 0)
    cross(a, 6, 0, s, 3)
    cross(a, 0, 3, s, 6)
    d: float = dot(a, 0, s, 0, 3)
    if d == 0.0:
        return False
    for i in range(3):
        for j in range(3):
            o[i*3+j] = s[j*3+i]/d
    return True


def right_svd(a: Fv, m: int, n: int, v: Fv, s: Fv) -> None:
    """QR pre-reduction followed by one-sided cyclic Jacobi on the right columns."""
    rows: int = m
    if m > 2*n:
        for j in range(n):
            k: int = j*n+j
            ss: float = 0.0
            for i in range(j, m):
                u: float = a[i*n+j]
                ss = ss + u*u
            h: float = sqrt(ss)
            if a[k] >= 0.0:
                h = -h
            if h != 0.0:
                q: float = a[k]-h
                tau: float = (h-a[k])/h
                for i in range(j+1, m):
                    a[i*n+j] = a[i*n+j]/q
                for d in range(j+1, n):
                    z: float = a[j*n+d]
                    for i in range(j+1, m):
                        z = z + a[i*n+j]*a[i*n+d]
                    z = tau*z
                    a[j*n+d] = a[j*n+d]-z
                    for i in range(j+1, m):
                        a[i*n+d] = a[i*n+d] - z*a[i*n+j]
                a[k] = h
        rows = n
        for i in range(n):
            for j in range(i):
                a[i*n+j] = 0.0
    for j in range(n):
        v[j*n+j] = 1.0
    for sweep in range(60):
        done: bool = True
        for p in range(n):
            for q in range(p+1, n):
                aa: float = 0.0
                bb: float = 0.0
                ab: float = 0.0
                for i in range(rows):
                    x: float = a[i*n+p]
                    y: float = a[i*n+q]
                    aa = aa + x*x
                    bb = bb + y*y
                    ab = ab + x*y
                if aa > 0.0 and bb > 0.0 and abs(ab) > 1.0e-15*sqrt(aa*bb):
                    done = False
                    z: float = (bb-aa)/(2.0*ab)
                    u: float = 1.0/(abs(z)+sqrt(1.0+z*z))
                    if z < 0.0:
                        u = -u
                    c: float = 1.0/sqrt(1.0+u*u)
                    t: float = c*u
                    for i in range(rows):
                        x: float = a[i*n+p]
                        y: float = a[i*n+q]
                        a[i*n+p] = c*x-t*y
                        a[i*n+q] = t*x+c*y
                    for i in range(n):
                        x: float = v[p*n+i]
                        y: float = v[q*n+i]
                        v[p*n+i] = c*x-t*y
                        v[q*n+i] = t*x+c*y
        if done:
            break
    for j in range(n):
        ss: float = 0.0
        for i in range(rows):
            u: float = a[i*n+j]
            ss = ss + u*u
        s[j] = sqrt(ss)


def extreme(s: Fv, n: int, smallest: bool, skip: int) -> int:
    k: int = 0
    if skip == 0:
        k = 1
    for i in range(n):
        if i != skip and ((smallest and s[i] < s[k]) or (not smallest and s[i] > s[k])):
            k = i
    return k


def normalize2(x: Fv, n: int, y: Fv, f: Fv) -> bool:
    a: float = 0.0
    b: float = 0.0
    for i in range(n):
        a = a+x[2*i]
        b = b+x[2*i+1]
    a = a/float(n)
    b = b/float(n)
    m: float = 0.0
    for i in range(n):
        u: float = x[2*i]-a
        w: float = x[2*i+1]-b
        m = m+sqrt(u*u+w*w)
    if m == 0.0:
        return False
    g: float = 1.4142135623730951/(m/float(n))
    f[0] = a
    f[1] = b
    f[2] = g
    for i in range(n):
        y[2*i] = (x[2*i]-a)*g
        y[2*i+1] = (x[2*i+1]-b)*g
    return True


def conditioned_h(a: Fv) -> bool:
    adj: Fv = zeros(9)
    cross(a, 3, 6, adj, 0)
    cross(a, 6, 0, adj, 3)
    cross(a, 0, 3, adj, 6)
    d: float = dot(a, 0, adj, 0, 3)
    return d*d > 1.0e-24*(dot(a,0,a,0,9)*dot(adj,0,adj,0,9))


def homography(x: Fv, y: Fv, n: int, h: Fv, inv: Fv) -> bool:
    a: Fv = zeros(2*n)
    b: Fv = zeros(2*n)
    f: Fv = zeros(3)
    g: Fv = zeros(3)
    if not normalize2(x, n, a, f) or not normalize2(y, n, b, g):
        return False
    rows: int = 2*n
    if rows < 9:
        rows = 9
    mat: Fv = zeros(9*rows)
    for i in range(n):
        u: float = a[2*i]
        w: float = a[2*i+1]
        s: float = b[2*i]
        t: float = b[2*i+1]
        j: int = 18*i
        mat[j] = u
        mat[j+1] = w
        mat[j+2] = 1.0
        mat[j+6] = -s*u
        mat[j+7] = -s*w
        mat[j+8] = -s
        mat[j+12] = u
        mat[j+13] = w
        mat[j+14] = 1.0
        mat[j+15] = -t*u
        mat[j+16] = -t*w
        mat[j+17] = -t
    v: Fv = zeros(81)
    s: Fv = zeros(9)
    right_svd(mat, rows, 9, v, s)
    idx: int = extreme(s, 9, True, -1)
    sec: int = extreme(s, 9, True, idx)
    if s[sec] <= s[extreme(s,9,False,-1)]*1.0e-12:
        return False
    m: Fv = zeros(9)
    xnorm: Fv = zeros(9)
    yinv: Fv = zeros(9)
    q: Fv = zeros(9)
    copy(v, idx*9, m, 0, 9)
    if not conditioned_h(m):
        return False
    xnorm[0] = f[2]
    xnorm[4] = f[2]
    xnorm[2] = -f[0]*f[2]
    xnorm[5] = -f[1]*f[2]
    xnorm[8] = 1.0
    yinv[0] = 1.0/g[2]
    yinv[4] = 1.0/g[2]
    yinv[2] = g[0]
    yinv[5] = g[1]
    yinv[8] = 1.0
    mm3(m, xnorm, q)
    mm3(yinv, q, h)
    return inv3(h, inv)


def transfer(h: Fv, x: float, y: float, u: float, w: float) -> float:
    z: float = (h[6]*x+h[7]*y)+h[8]
    if z == 0.0:
        return 1.0e300
    a: float = ((h[0]*x+h[1]*y)+h[2])/z-u
    b: float = ((h[3]*x+h[4]*y)+h[5])/z-w
    return a*a+b*b


def score(h: Fv, inv: Fv, x: Fv, y: Fv, keep: Iv, rank: Fv) -> None:
    n: float = 0.0
    sum0: float = 0.0
    for i in range(400):
        u: float = x[2*i]
        w: float = x[2*i+1]
        a: float = y[2*i]
        b: float = y[2*i+1]
        e: float = transfer(h,u,w,a,b)+transfer(inv,a,b,u,w)
        keep[i] = 0
        if e <= 1.0e-12:
            keep[i] = 1
            n = n+1.0
            sum0 = sum0+e
    rank[0] = n
    rank[1] = sum0


def ranked(a: Fv, b: Fv) -> bool:
    return a[0] > b[0] or (a[0] == b[0] and a[1] < b[1])


def hom_run(x: Fv, y: Fv, out: Fv) -> None:
    rng: U32 = 47
    bx: Fv = zeros(800)
    by: Fv = zeros(800)
    h: Fv = zeros(9)
    inv: Fv = zeros(9)
    rank: Fv = zeros(2)
    best: Fv = zeros(2)
    keep: Iv = izeros(400)
    test: Iv = izeros(400)
    ix: Iv = izeros(4)
    for it in range(500):
        for j in range(4):
            rng = lcg(rng)
            i: int = sample_index(rng, 400)
            k: int = 0
            while k < j:
                if i == ix[k]:
                    i = (i+1)%400
                    k = 0
                else:
                    k = k+1
            ix[j] = i
            copy(x, 2*i, bx, 2*j, 2)
            copy(y, 2*i, by, 2*j, 2)
        if not homography(bx, by, 4, h, inv):
            continue
        score(h, inv, x, y, keep, rank)
        if not ranked(rank,best) or rank[0] < 4.0:
            continue
        copy(h, 0, out, 0, 9)
        for local in range(4):
            n: int = 0
            for i in range(400):
                if keep[i] != 0:
                    copy(x,2*i,bx,2*n,2)
                    copy(y,2*i,by,2*n,2)
                    n = n+1
            if not homography(bx,by,n,h,inv):
                break
            trial: Fv = zeros(2)
            score(h,inv,x,y,test,trial)
            if not ranked(trial,rank):
                break
            copy(trial,0,rank,0,2)
            copy(h,0,out,0,9)
            for j in range(400):
                keep[j] = test[j]
        copy(rank,0,best,0,2)
        for j in range(400):
            out[9+j] = float(keep[j])
    d: float = out[8]
    for j in range(9):
        out[j] = out[j]/d


def exp_pose(p: Fv, offset: int, d: Fv, j: int, dest: Fv) -> None:
    x: float = d[j]
    y: float = d[j+1]
    z: float = d[j+2]
    s: float = (x*x+y*y)+z*z
    a: float = 1.0
    b: float = 0.5
    c: float = 1.0/6.0
    if s < 1.0e-6:
        a = 1.0+s*(-1.0/6.0+s/120.0)
        b = 0.5+s*(-1.0/24.0+s/720.0)
        c = 1.0/6.0+s*(-1.0/120.0+s/5040.0)
    else:
        th: float = sqrt(s)
        a = sin(th)/th
        b = (1.0-cos(th))/s
        c = (1.0-a)/s
    w: Fv = zeros(9)
    ww: Fv = zeros(9)
    r: Fv = zeros(9)
    h: Fv = zeros(9)
    w[1] = -z
    w[2] = y
    w[3] = z
    w[5] = -x
    w[6] = -y
    w[7] = x
    mm3(w,w,ww)
    for k in range(9):
        u: float = 0.0
        if k%4 == 0:
            u = 1.0
        r[k] = u+(a*w[k]+b*ww[k])
        h[k] = u+(b*w[k]+c*ww[k])
    for i in range(3):
        for k in range(3):
            dest[offset+3*i+k] = (r[3*i]*p[offset+k]+r[3*i+1]*p[offset+3+k])+r[3*i+2]*p[offset+6+k]
        dest[offset+9+i] = dot(r,3*i,p,offset+9,3)+dot(h,3*i,d,j+3,3)


def camera_xyz(p: Fv, j: int, x: Fv, i: int, q: Fv) -> None:
    for z in range(3):
        q[z] = dot(p,j+3*z,x,i,3)+p[j+9+z]


def distort(u: float, w: float, y: Fv, j: Fv) -> None:
    xx: float = u*u
    yy: float = w*w
    xy: float = u*w
    s: float = xx+yy
    g: float = 1.0+s*(-0.08+s*(0.01+s*(-0.001)))
    h: float = 2.0*(-0.08+s*(0.02+s*(-0.003)))
    y[0] = (u*g+0.0008*xy)-0.0007*(s+2.0*xx)
    y[1] = (w*g-0.0014*xy)+0.0004*(s+2.0*yy)
    j[0] = (g+h*xx)+(0.0008*w+3.0*(-0.0014*u))
    j[1] = h*xy+(0.0008*u-0.0014*w)
    j[2] = (g+h*yy)+(3.0*(0.0008*w)-0.0014*u)


def project(p: Fv, j: int, x: Fv, i: int, f: float, y: Fv, jc: Fv, jp: Fv, deriv: bool) -> bool:
    q: Fv = zeros(3)
    h: Fv = zeros(3)
    camera_xyz(p,j,x,i,q)
    z: float = q[2]
    if z <= 0.0:
        return False
    u: float = q[0]/z
    w: float = q[1]/z
    distort(u,w,y,h)
    y[0] = y[0]*f
    y[1] = y[1]*f
    if deriv:
        for row in range(2):
            a: float = (f*h[row])/z
            b: float = (f*h[row+1])/z
            c: float = -(a*u+b*w)
            k: int = 6*row
            jc[k] = c*q[1]-b*z
            jc[k+1] = a*z-c*q[0]
            jc[k+2] = b*q[0]-a*q[1]
            jc[k+3] = a
            jc[k+4] = b
            jc[k+5] = c
            for l in range(3):
                jp[3*row+l] = (a*p[j+l]+b*p[j+3+l])+c*p[j+6+l]
    return True


def undistort(x: float, y: float, out: Fv, i: int) -> bool:
    u: float = x
    w: float = y
    d: Fv = zeros(2)
    j: Fv = zeros(3)
    trial: Fv = zeros(2)
    jj: Fv = zeros(3)
    for step in range(41):
        distort(u,w,d,j)
        a: float = d[0]-x
        b: float = d[1]-y
        e: float = a*a+b*b
        det: float = j[0]*j[2]-j[1]*j[1]
        if not (j[0] > 0.0 and j[2] > 0.0 and det > 0.0 and det-det == 0.0 and e-e == 0.0):
            return False
        if e <= 5.0e-32*(1.0+(x*x+y*y)):
            out[i] = u
            out[i+1] = w
            return True
        dx: float = (j[2]*a-j[1]*b)/det
        dy: float = (j[0]*b-j[1]*a)/det
        scale: float = 1.0
        taken: bool = False
        left: int = 12
        if step == 40:
            left = 0
        for ls in range(left):
            aa: float = u-scale*dx
            bb: float = w-scale*dy
            distort(aa,bb,trial,jj)
            da: float = trial[0]-x
            db: float = trial[1]-y
            d0: float = jj[0]*jj[2]-jj[1]*jj[1]
            if (da*da+db*db < e and jj[0] > 0.0 and jj[2] > 0.0 and d0 > 0.0 and d0-d0 == 0.0):
                u = aa
                w = bb
                taken = True
                break
            scale = scale*0.5
        if not taken:
            correction: float = dx*dx+dy*dy
            if (correction-correction == 0.0 and correction <= 1.0e-28*(1.0+(u*u+w*w)) and e <= 1.0e-24*(1.0+(x*x+y*y))):
                out[i] = u
                out[i+1] = w
                return True
            return False
    return False


def damp(x: float, mu: float) -> float:
    if x > 1.0:
        return x+mu*x
    return x+mu


def chol(h: Fv, g: Fv, n: int, d: Fv) -> bool:
    for i in range(n):
        u: int = i*n
        for j in range(i+1):
            v: int = j*n
            t: float = dot(h,u,h,v,j)
            q: float = h[u+j]-t
            if i == j:
                if q <= 0.0:
                    return False
                h[u+i] = sqrt(q)
            else:
                h[u+j] = q/h[v+j]
        d[i] = (-g[i]-dot(h,u,d,0,i))/h[u+i]
    for idx in range(n):
        i: int = n-1-idx
        s: float = 0.0
        for j in range(i+1,n):
            s = s+h[j*n+i]*d[j]
        d[i] = (d[i]-s)/h[i*n+i]
    return True


def grad(a: Fv, n: int, ex: float, ey: float, g: Fv, k: int) -> None:
    for i in range(n):
        g[k+i] = g[k+i]+(a[i]*ex+a[n+i]*ey)


def gram(a: Fv, b: Fv, na: int, nb: int, h: Fv, k: int) -> None:
    for i in range(na):
        for j in range(nb):
            h[k+i*nb+j] = h[k+i*nb+j]+(a[i]*b[j]+a[na+i]*b[nb+j])


def gram_self(a: Fv, n: int, h: Fv, k: int) -> None:
    for i in range(n):
        for j in range(n):
            h[k+i*n+j] = h[k+i*n+j]+(a[i]*a[j]+a[n+i]*a[n+j])


def pose_cost(p: Fv, x: Fv, base: int, y: Fv, start: int, n: int, f: float) -> float:
    q: Fv = zeros(2)
    jc: Fv = zeros(12)
    jp: Fv = zeros(6)
    s: float = 0.0
    for i in range(n):
        if not project(p,0,x,base+3*i,f,q,jc,jp,False):
            return 1.0e300
        u: float = q[0]-y[start+2*i]
        w: float = q[1]-y[start+2*i+1]
        s = s+(u*u+w*w)
    return s


def pose_lm(p: Fv, x: Fv, base: int, y: Fv, start: int, n: int, f: float) -> None:
    c: float = pose_cost(p,x,base,y,start,n,f)
    mu: float = 1.0e-6
    pp: Fv = zeros(12)
    q: Fv = zeros(2)
    jc: Fv = zeros(12)
    jp: Fv = zeros(6)
    d: Fv = zeros(6)
    for it in range(35):
        if c <= 1.0e-29:
            break
        g: Fv = zeros(6)
        h: Fv = zeros(36)
        for i in range(n):
            if not project(p,0,x,base+3*i,f,q,jc,jp,True):
                return
            grad(jc,6,q[0]-y[start+2*i],q[1]-y[start+2*i+1],g,0)
            gram_self(jc,6,h,0)
        for k in range(6):
            h[k*7] = damp(h[k*7],mu)
        if chol(h,g,6,d):
            exp_pose(p,0,d,0,pp)
            c1: float = pose_cost(pp,x,base,y,start,n,f)
            if c1 < c:
                c = c1
                copy(pp,0,p,0,12)
                mu = mu*0.25
                continue
            s: float = 0.0
            for k in range(6):
                s = s+d[k]*d[k]
            if s <= 1.0e-30:
                break
        mu = mu*10.0


def kabsch(m: Fv, r: Fv) -> None:
    t: Fv = zeros(9)
    v: Fv = zeros(9)
    s: Fv = zeros(3)
    copy(m,0,t,0,9)
    right_svd(t,3,3,v,s)
    first: int = extreme(s,3,False,-1)
    second: int = extreme(s,3,False,first)
    a: Fv = zeros(9)
    b: Fv = zeros(9)
    u: Fv = zeros(9)
    w: Fv = zeros(9)
    copy(v,3*first,b,0,3)
    copy(v,3*second,b,3,3)
    cross(b,0,3,w,6)
    copy(b,0,w,0,6)
    for i in range(3):
        a[i] = dot(m,3*i,w,0,3)/s[first]
        a[3+i] = dot(m,3*i,w,3,3)/s[second]
    cross(a,0,3,u,6)
    copy(a,0,u,0,6)
    for i in range(3):
        for j in range(3):
            r[3*i+j] = (u[i]*w[j]+u[3+i]*w[3+j])+u[6+i]*w[6+j]


def epnp_align(xc: Fv, mean: Fv, sc: float, alpha: Fv, v: Fv, k: int, beta: float, p: Fv) -> None:
    c: Fv = zeros(120)
    cm: Fv = zeros(3)
    for i in range(40):
        for j in range(3):
            s0: float = 0.0
            for d0 in range(4):
                s0 = s0+alpha[4*i+d0]*(beta*v[k+3*d0+j])
            c[3*i+j] = s0
            cm[j] = cm[j]+s0/40.0
    cov: Fv = zeros(9)
    for i in range(40):
        for j in range(3):
            for z in range(3):
                cov[3*j+z] = cov[3*j+z]+(c[3*i+j]-cm[j])*xc[3*i+z]
    kabsch(cov,p)
    for i in range(3):
        p[9+i] = sc*(cm[i]-dot(p,3*i,mean,0,3))


def epnp(x: Fv, start: int, y: Fv, off: int, p: Fv) -> None:
    """The exact spatial fixture exercises EPnP's one-dimensional metric branch."""
    n: int = 40
    f: float = 24.0
    xc: Fv = zeros(120)
    mean: Fv = zeros(3)
    a: Fv = zeros(120)
    vt: Fv = zeros(9)
    s: Fv = zeros(3)
    sc: float = 0.0
    for i in range(120):
        val: float = abs(x[start+i])
        if val > sc:
            sc = val
    for i in range(n):
        for j in range(3):
            mean[j] = mean[j]+(x[start+3*i+j]/sc)/40.0
    for i in range(120):
        xc[i] = x[start+i]/sc-mean[i%3]
        a[i] = xc[i]
    right_svd(a,n,3,vt,s)
    alpha: Fv = zeros(160)
    uv: Fv = zeros(80)
    d: Fv = zeros(960)
    for i in range(n):
        if not undistort(y[off+2*i]/f,y[off+2*i+1]/f,uv,2*i):
            p[0] = 1000.0
            return
        b: float = 1.0
        for j in range(3):
            g: float = dot(vt,j*3,xc,3*i,3)/(s[j]/sqrt(40.0))
            alpha[4*i+j+1] = g
            b = b-g
        alpha[4*i] = b
        for j in range(4):
            z: float = alpha[4*i+j]
            d[24*i+3*j] = z
            d[24*i+3*j+2] = -z*uv[2*i]
            d[24*i+12+3*j+1] = z
            d[24*i+12+3*j+2] = -z*uv[2*i+1]
    v: Fv = zeros(144)
    ss: Fv = zeros(12)
    right_svd(d,80,12,v,ss)
    k: int = extreme(ss,12,True,-1)*12
    num: float = 0.0
    denom: float = 0.0
    for i in range(1,4):
        for j in range(i):
            q: float = 0.0
            for a0 in range(3):
                t: float = v[k+3*i+a0]-v[k+3*j+a0]
                q = q+t*t
            dist: float = s[i-1]*s[i-1]/40.0
            if j > 0:
                dist = dist+s[j-1]*s[j-1]/40.0
            num = num+q*dist
            denom = denom+q*q
    beta: float = sqrt(num/denom)
    other: Fv = zeros(12)
    epnp_align(xc,mean,sc,alpha,v,k,beta,p)
    epnp_align(xc,mean,sc,alpha,v,k,-beta,other)
    if pose_cost(other,x,start,y,off,n,f) < pose_cost(p,x,start,y,off,n,f):
        copy(other,0,p,0,12)
    pose_lm(p,x,start,y,off,n,f)


def epnp_run(x: Fv, y: Fv, out: Fv) -> None:
    p: Fv = zeros(12)
    for i in range(500):
        epnp(x,120*i,y,80*i,p)
        copy(p,0,out,12*i,12)


def point_inverse(b: Fv, j: int, mu: float, v: Fv) -> None:
    l0: float = sqrt(damp(b[j],mu))
    l10: float = b[j+3]/l0
    l20: float = b[j+6]/l0
    l1: float = sqrt(damp(b[j+4],mu)-l10*l10)
    l21: float = (b[j+7]-l20*l10)/l1
    l2: float = sqrt((damp(b[j+8],mu)-l20*l20)-l21*l21)
    a: float = 1.0/l0
    u: float = 1.0/l1
    c: float = 1.0/l2
    d: float = -l10*(a*u)
    e: float = -l21*(u*c)
    f: float = -c*(l20*a+l21*d)
    v[j] = (a*a+d*d)+f*f
    v[j+1] = d*u+f*e
    v[j+2] = f*c
    v[j+3] = v[j+1]
    v[j+4] = u*u+e*e
    v[j+5] = e*c
    v[j+6] = v[j+2]
    v[j+7] = v[j+5]
    v[j+8] = c*c


def ba_cost(p: Fv, x: Fv, ix: Fv, y: Fv) -> float:
    r: Fv = zeros(2)
    a: Fv = zeros(12)
    b: Fv = zeros(6)
    s: float = 0.0
    for e in range(1600):
        c: int = integer(ix[2*e])
        q: int = integer(ix[2*e+1])
        if not project(p,12*c,x,3*q,480.0,r,a,b,False):
            return 1.0e300
        ex: float = r[0]-y[2*e]
        ey: float = r[1]-y[2*e+1]
        s = s+(ex*ex+ey*ey)
    return s


def integer(x):
    return int(x)


def ba_normal(p: Fv, x: Fv, ix: Fv, y: Fv, u: Fv, v: Fv, w: Fv, gc: Fv, gp: Fv) -> None:
    r: Fv = zeros(2)
    a: Fv = zeros(12)
    b: Fv = zeros(6)
    for e in range(1600):
        c: int = integer(ix[2*e])
        q: int = integer(ix[2*e+1])
        project(p,12*c,x,3*q,480.0,r,a,b,True)
        ex: float = r[0]-y[2*e]
        ey: float = r[1]-y[2*e+1]
        if q == 0:
            b[2] = 0.0
            b[5] = 0.0
        gram_self(b,3,v,9*q)
        grad(b,3,ex,ey,gp,3*q)
        if c > 0:
            gram_self(a,6,u,(c-1)*36)
            grad(a,6,ex,ey,gc,(c-1)*6)
            gram(a,b,6,3,w,18*e)


def schur(ix: Fv, u: Fv, v: Fv, w: Fv, gc: Fv, gp: Fv, head: Iv, next0: Iv, mu: float, dc: Fv, dp: Fv) -> bool:
    n: int = 66
    h: Fv = zeros(4356)
    b: Fv = zeros(18)
    g: Fv = zeros(66)
    vi: Fv = zeros(1800)
    dd: Fv = zeros(3)
    for c in range(11):
        for i in range(6):
            for j in range(i+1):
                d: float = u[c*36+i*6+j]
                if i == j:
                    d = damp(d,mu)
                h[(6*c+i)*n+6*c+j] = d
    copy(gc,0,g,0,n)
    for q in range(200):
        point_inverse(v,9*q,mu,vi)
    for e in range(1600):
        c: int = integer(ix[2*e])-1
        if c < 0:
            continue
        q: int = integer(ix[2*e+1])
        for i in range(6):
            for j in range(3):
                b[3*i+j] = dot(w,18*e+3*i,vi,9*q+3*j,3)
            g[c*6+i] = g[c*6+i]-dot(b,3*i,gp,3*q,3)
        f: int = head[q]
        while f >= 0:
            d: int = integer(ix[2*f])-1
            if d >= 0 and d <= c:
                for i in range(6):
                    for j in range(6):
                        row: int = 6*c+i
                        col: int = 6*d+j
                        if row >= col:
                            z: int = row*n+col
                            h[z] = h[z]-dot(b,3*i,w,18*f+3*j,3)
            f = next0[f]
    if not chol(h,g,66,dc):
        return False
    for q in range(200):
        copy(gp,3*q,dd,0,3)
        e: int = head[q]
        while e >= 0:
            c: int = integer(ix[2*e])-1
            if c >= 0:
                for j in range(3):
                    for i in range(6):
                        dd[j] = dd[j]+w[18*e+3*i+j]*dc[6*c+i]
            e = next0[e]
        for j in range(3):
            dp[3*q+j] = -dot(vi,9*q+3*j,dd,0,3)
    return True


def ba_run(p0: Fv, x0: Fv, ix: Fv, y: Fv, o: Fv) -> None:
    head: Iv = izeros(200)
    next0: Iv = izeros(1600)
    for i in range(200):
        head[i] = -1
    for e in range(1600):
        q: int = integer(ix[2*e+1])
        next0[e] = head[q]
        head[q] = e
    p: Fv = zeros(144)
    x: Fv = zeros(600)
    pt: Fv = zeros(144)
    xt: Fv = zeros(600)
    dc: Fv = zeros(66)
    dp: Fv = zeros(600)
    u: Fv = zeros(396)
    v: Fv = zeros(1800)
    w: Fv = zeros(28800)
    gc: Fv = zeros(66)
    gp: Fv = zeros(600)
    copy(p0,0,p,0,144)
    copy(x0,0,x,0,600)
    cost: float = ba_cost(p,x,ix,y)
    mu: float = 1.0e-4
    fresh: bool = True
    for it in range(20):
        if cost <= 1.0e-30 or mu > 1.0e12:
            break
        if fresh:
            for i in range(28800):
                w[i] = 0.0
            for i in range(1800):
                v[i] = 0.0
            for i in range(600):
                gp[i] = 0.0
            for i in range(396):
                u[i] = 0.0
            for i in range(66):
                gc[i] = 0.0
            ba_normal(p,x,ix,y,u,v,w,gc,gp)
            fresh = False
        if schur(ix,u,v,w,gc,gp,head,next0,mu,dc,dp):
            copy(p,0,pt,0,12)
            for c in range(1,12):
                exp_pose(p,12*c,dc,6*(c-1),pt)
            for k in range(600):
                xt[k] = x[k]+dp[k]
            trial: float = ba_cost(pt,xt,ix,y)
            if trial < cost:
                copy(pt,0,p,0,144)
                copy(xt,0,x,0,600)
                cost = trial
                mu = mu*0.25
                if mu < 1.0e-15:
                    mu = 1.0e-15
                fresh = True
                continue
            norm: float = 0.0
            for k in range(66):
                norm = norm+dc[k]*dc[k]
            for k in range(600):
                norm = norm+dp[k]*dp[k]
            if norm <= 1.0e-32:
                break
        mu = mu*8.0
    copy(p,0,o,0,144)
    copy(x,0,o,144,600)
