# Portable authoring recipe for the independent manifold benchmark arms.
# I/F scalar conversions are explicit, D/J denote packed float64 / int64 arrays.

def pm(s: int) -> int:
    return s * 48271 % 2147483647

def fixture(n: int, d: int, per: int, seed: int) -> D:
    x: D = dnew(n*d)
    s: int = seed
    for p in range(n*d):
        s = pm(s)
        v: float = 0.0
        if p % d == p // d // per:
            v = 8.0
        x[p] = v + F(s % 2048 - 1024) / 1024.0
    return x

def square_dist(x: D, a: int, b: int, d: int) -> float:
    q: float = 0.0
    for j in range(d):
        z: float = x[a+j] - x[b+j]
        q += z*z
    return q

def squared(x: D, n: int, d: int) -> D:
    sq: D = dnew(n*n)
    for i in range(n):
        for j in range(i+1,n):
            v: float = square_dist(x,i*d,j*d,d)
            sq[i*n+j] = v
            sq[j*n+i] = v
    return sq

def gap_energy(delta: float, gap: float, beta: float) -> float:
    if beta <= 1.0:
        return beta * delta / gap
    return beta * (delta / gap)

def probabilities(sq: D, n: int, target: float) -> D:
    p: D = dnew(n*n)
    for i in range(n):
        m: float = 1e220
        gap: float = 1e220
        row: int = i*n
        for j in range(n):
            if j != i:
                m = mn(m,sq[row+j])
        for j in range(n):
            v: float = sq[row+j]-m
            if j != i and v > 0.0:
                gap = mn(gap,v)
        lo: float = 0.0
        hi: float = 750.0
        beta: float = 375.0
        z: float = 0.0
        for t in range(1201):
            z = 0.0
            weighted: float = 0.0
            for j in range(n):
                if j != i:
                    u: float = gap_energy(sq[row+j]-m,gap,beta)
                    w: float = 0.0
                    if u <= 745.0:
                        w = exp(-u)
                        weighted += u*w
                    z += w
                    p[row+j] = w
            h: float = log(z)+weighted/z
            if abs(h-target) < 5e-12:
                break
            if h > target:
                lo = beta
                beta = 0.5*(beta+hi)
            else:
                hi = beta
                beta = 0.5*(lo+beta)
        for j in range(n):
            p[row+j] /= z
    for i in range(n):
        for j in range(i+1,n):
            v: float = (p[i*n+j]+p[j*n+i])/F(2*n)
            p[i*n+j] = v
            p[j*n+i] = v
    return p

def quadrant(x: float, y: float, mx: float, my: float) -> int:
    q: int = 0
    if x >= mx:
        q += 1
    if y >= my:
        q += 2
    return q

def tree(y: D, order: J, temp: J, node: J, info: D, used: J, lo: int, hi: int, depth: int) -> int:
    if lo == hi:
        return -1
    idx: int = used[0]
    used[0] += 1
    ib: int = idx*7
    fb: int = idx*5
    lx: float = y[2*order[lo]]
    ly: float = y[2*order[lo]+1]
    hx: float = lx
    hy: float = ly
    sx: float = lx
    sy: float = ly
    n: int = hi-lo
    for p in range(lo+1,hi):
        xa: float = y[2*order[p]]
        ya: float = y[2*order[p]+1]
        lx = mn(lx,xa)
        hx = mx(hx,xa)
        ly = mn(ly,ya)
        hy = mx(hy,ya)
        sx += xa
        sy += ya
    w: float = mx(hx-lx,hy-ly)
    cx: float = 0.5*(lx+hx)
    cy: float = 0.5*(ly+hy)
    info[fb] = sx/F(n)
    info[fb+1] = sy/F(n)
    info[fb+2] = w
    info[fb+3] = cx
    info[fb+4] = cy
    node[ib] = lo
    node[ib+1] = hi
    node[ib+2] = 0
    if w == 0.0:
        info[fb] = lx
        info[fb+1] = ly
        node[ib+2] = 1
        return idx
    if depth == 0:
        return idx
    node[ib+2] = 2
    a: int = 0
    b: int = 0
    c: int = 0
    for p in range(lo,hi):
        q: int = quadrant(y[2*order[p]],y[2*order[p]+1],cx,cy)
        if q == 0:
            a += 1
        elif q == 1:
            b += 1
        elif q == 2:
            c += 1
    p0: int = lo+a
    p1: int = p0+b
    p2: int = p1+c
    p3: int = hi
    for p in range(lo,hi):
        q: int = quadrant(y[2*order[p]],y[2*order[p]+1],cx,cy)
        if q == 0:
            p0 -= 1
            temp[p0] = order[p]
        elif q == 1:
            p1 -= 1
            temp[p1] = order[p]
        elif q == 2:
            p2 -= 1
            temp[p2] = order[p]
        else:
            p3 -= 1
            temp[p3] = order[p]
    for p in range(lo,hi):
        order[p] = temp[p]
    node[ib+3] = tree(y,order,temp,node,info,used,p0,p1,depth-1)
    node[ib+4] = tree(y,order,temp,node,info,used,p1,p2,depth-1)
    node[ib+5] = tree(y,order,temp,node,info,used,p2,p3,depth-1)
    node[ib+6] = tree(y,order,temp,node,info,used,p3,hi,depth-1)
    return idx

def repulse(y: D, order: J, node: J, info: D, out: D, idx: int, i: int, inside: int) -> None:
    if idx < 0:
        return
    ib: int = idx*7
    fb: int = idx*5
    x: float = y[2*i]
    v: float = y[2*i+1]
    dx: float = x-info[fb]
    dy: float = v-info[fb+1]
    sq: float = dx*dx+dy*dy
    w: float = info[fb+2]
    kind: int = node[ib+2]
    mass: int = node[ib+1]-node[ib]
    if kind == 1 or (kind == 2 and inside == 0 and w*w < 0.25*sq):
        if kind == 1:
            mass -= inside
        q: float = 1.0/(1.0+sq)
        mq: float = F(mass)*q
        out[0] += mq
        out[1] += (dx*mq)*q
        out[2] += (dy*mq)*q
    elif kind == 2:
        k: int = -1
        if inside != 0:
            k = quadrant(x,v,info[fb+3],info[fb+4])
        for q in range(4):
            repulse(y,order,node,info,out,node[ib+3+q],i,I(k == q))
    else:
        for p in range(node[ib],node[ib+1]):
            j: int = order[p]
            if j != i:
                a: float = x-y[2*j]
                b: float = v-y[2*j+1]
                q: float = 1.0/(1.0+(a*a+b*b))
                out[0] += q
                out[1] += (a*q)*q
                out[2] += (b*q)*q

def bh_force(y: D, order: J, temp: J, node: J, info: D, used: J, row: D, rep: D, n: int) -> float:
    used[0] = 0
    for i in range(n):
        order[i] = i
    rt: int = tree(y,order,temp,node,info,used,0,n,32)
    z: float = 0.0
    for i in range(n):
        row[0] = 0.0
        row[1] = 0.0
        row[2] = 0.0
        repulse(y,order,node,info,row,rt,i,1)
        z += row[0]
        rep[2*i] = row[1]
        rep[2*i+1] = row[2]
    return z

def kl_pairs(p: D, y: D, stats: D, n: int, plogp: float) -> None:
    z: float = 0.0
    s: float = 0.0
    for i in range(n):
        for j in range(i+1,n):
            den: float = 1.0+square_dist(y,2*i,2*j,2)
            z += 1.0/den
            u: float = p[i*n+j]
            if u != 0.0:
                s += u*log(den)
    stats[0] = 2.0*z
    stats[1] = plogp+(2.0*s+log(stats[0]))

def attraction(p: D, y: D, g: D, n: int, iz: float, ex: float) -> None:
    for i in range(2*n):
        g[i] = 0.0
    for i in range(n):
        xa: float = y[2*i]
        ya: float = y[2*i+1]
        for j in range(i+1,n):
            dx: float = xa-y[2*j]
            dy: float = ya-y[2*j+1]
            q: float = 1.0/(1.0+(dx*dx+dy*dy))
            w: float = (4.0*q)*(ex*p[i*n+j]-q*iz)
            u: float = dx*w
            v: float = dy*w
            g[2*i] += u
            g[2*j] -= u
            g[2*i+1] += v
            g[2*j+1] -= v

def tsne(x: D, n: int, steps: int, bh: int, check: J) -> None:
    sq: D = squared(x,n,16)
    p: D = probabilities(sq,n,log(30.0))
    dropd(sq)
    y: D = dnew(2*n)
    g: D = dnew(2*n)
    v: D = dnew(2*n)
    gains: D = dnew(2*n)
    rep: D = dnew(2*n)
    info: D = dnew((32*n+1)*5)
    node: J = jnew((32*n+1)*7)
    order: J = jnew(n)
    temp: J = jnew(n)
    used: J = jnew(1)
    row: D = dnew(3)
    stats: D = dnew(2)
    st: int = 74
    for i in range(2*n):
        a: int = pm(st)
        st = pm(a)
        y[i] = 0.0001*(sqrt(-2.0*log(F(a)/2147483647.0))*cos(6.283185307179586*(F(st)/2147483647.0)))
        gains[i] = 1.0
    plogp: float = 0.0
    for i in range(n):
        for j in range(i+1,n):
            a: float = p[i*n+j]
            if a != 0.0:
                plogp += a*log(a)
    for i in range(steps+1):
        kl_pairs(p,y,stats,n,2.0*plogp)
        if i == 0:
            check[0] = quant(stats[1])
        if i == steps // 2:
            check[1] = quant(stats[1])
        if i == steps:
            check[2] = quant(stats[1])
            break
        iz: float = 1.0/stats[0]
        ex: float = 1.0
        mom: float = 0.8
        if i < 50:
            ex = 4.0
            mom = 0.5
        if bh != 0:
            iz = 0.0
        attraction(p,y,g,n,iz,ex)
        if bh != 0:
            inv: float = 4.0/bh_force(y,order,temp,node,info,used,row,rep,n)
            for j in range(2*n):
                g[j] -= inv*rep[j]
        sx: float = 0.0
        sy: float = 0.0
        for j in range(2*n):
            if (g[j] > 0.0) == (v[j] > 0.0):
                gains[j] = mx(0.01,0.8*gains[j])
            else:
                gains[j] += 0.2
            v[j] = mom*v[j]-40.0*(gains[j]*g[j])
            y[j] += v[j]
            if j % 2 == 0:
                sx += y[j]
            else:
                sy += y[j]
        sx /= F(n)
        sy /= F(n)
        for j in range(n):
            y[2*j] -= sx
            y[2*j+1] -= sy
    dropd(p)
    dropd(y)
    dropd(g)
    dropd(v)
    dropd(gains)
    dropd(rep)
    dropd(info)
    dropd(row)
    dropd(stats)
    dropj(node)
    dropj(order)
    dropj(temp)
    dropj(used)

def scale_stress(d: D, y: D, n: int) -> None:
    cross: float = 0.0
    fit: float = 0.0
    for i in range(n):
        for j in range(i+1,n):
            q: float = square_dist(y,2*i,2*j,2)
            fit += q
            cross += sqrt(q)*d[i*n+j]
    scale: float = cross/fit
    for i in range(2*n):
        y[i] *= scale

def stress(d: D, y: D, n: int, out: D) -> None:
    raw: float = 0.0
    fit: float = 0.0
    for i in range(n):
        for j in range(i+1,n):
            q: float = square_dist(y,2*i,2*j,2)
            e: float = sqrt(q)-d[i*n+j]
            raw += e*e
            fit += q
    out[0] = raw
    out[1] = sqrt(raw/fit)

def majorize(d: D, y: D, z: D, n: int) -> None:
    for i in range(n):
        a: float = 0.0
        b: float = 0.0
        for j in range(n):
            dx: float = y[2*i]-y[2*j]
            dy: float = y[2*i+1]-y[2*j+1]
            q: float = sqrt(dx*dx+dy*dy)
            if q > 0.0:
                a += d[i*n+j]*(dx/q)
                b += d[i*n+j]*(dy/q)
        z[2*i] = a*(1.0/F(n))
        z[2*i+1] = b*(1.0/F(n))

def smacof(d: D, seed: D, n: int, check: J) -> None:
    peak: float = 0.0
    for i in range(n*n):
        peak = mx(peak,d[i])
    for i in range(n*n):
        d[i] /= peak
    peak = 0.0
    for i in range(2*n):
        peak = mx(peak,abs(seed[i]))
    y: D = dnew(2*n)
    z: D = dnew(2*n)
    st: D = dnew(2)
    sx: float = 0.0
    sy: float = 0.0
    for i in range(n):
        sx += seed[2*i]/peak
        sy += seed[2*i+1]/peak
    sx /= F(n)
    sy /= F(n)
    for i in range(n):
        y[2*i] = seed[2*i]/peak-sx
        y[2*i+1] = seed[2*i+1]/peak-sy
    scale_stress(d,y,n)
    stress(d,y,n,st)
    first: float = st[0]
    raw: float = st[0]
    norm: float = st[1]
    for i in range(60):
        majorize(d,y,z,n)
        scale_stress(d,z,n)
        stress(d,z,n,st)
        if st[0] <= raw and st[1] <= norm:
            raw = st[0]
            norm = st[1]
            for j in range(2*n):
                y[j] = z[j]
    check[1] = quant(raw/first)
    check[2] = quant(norm)
    dropd(y)
    dropd(z)
    dropd(st)

def householder(v: D, d: D, e: D, n: int) -> None:
    for j in range(n):
        d[j] = v[(n-1)*n+j]
    for i in range(n-1,0,-1):
        scale: float = 0.0
        h: float = 0.0
        for k in range(i):
            scale += abs(d[k])
        if scale == 0.0:
            e[i] = d[i-1]
            for j in range(i):
                d[j] = v[(i-1)*n+j]
                v[i*n+j] = 0.0
                v[j*n+i] = 0.0
        else:
            for k in range(i):
                d[k] /= scale
                h += d[k]*d[k]
            f: float = d[i-1]
            g: float = sqrt(h)
            if f > 0.0:
                g = -g
            e[i] = scale*g
            h -= f*g
            d[i-1] = f-g
            for j in range(i):
                e[j] = 0.0
            for j in range(i):
                f = d[j]
                v[j*n+i] = f
                g = e[j]+v[j*n+j]*f
                for k in range(j+1,i):
                    g += v[k*n+j]*d[k]
                    e[k] += v[k*n+j]*f
                e[j] = g
            f = 0.0
            for j in range(i):
                e[j] /= h
                f += e[j]*d[j]
            hh: float = f/(h+h)
            for j in range(i):
                e[j] -= hh*d[j]
            for j in range(i):
                f = d[j]
                g = e[j]
                for k in range(j,i):
                    v[k*n+j] -= f*e[k]+g*d[k]
                d[j] = v[(i-1)*n+j]
                v[i*n+j] = 0.0
        d[i] = h
    for i in range(n-1):
        v[(n-1)*n+i] = v[i*n+i]
        v[i*n+i] = 1.0
        h: float = d[i+1]
        if h != 0.0:
            for k in range(i+1):
                d[k] = v[k*n+i+1]/h
            for j in range(i+1):
                g: float = 0.0
                for k in range(i+1):
                    g += v[k*n+i+1]*v[k*n+j]
                for k in range(i+1):
                    v[k*n+j] -= g*d[k]
        for k in range(i+1):
            v[k*n+i+1] = 0.0
    for j in range(n):
        d[j] = v[(n-1)*n+j]
        v[(n-1)*n+j] = 0.0
    v[n*n-1] = 1.0
    e[0] = 0.0

def rotate_columns(v: D, n: int, i: int, c: float, s: float) -> None:
    for k in range(n):
        h: float = v[k*n+i+1]
        v[k*n+i+1] = s*v[k*n+i]+c*h
        v[k*n+i] = c*v[k*n+i]-s*h

def ql(v: D, d: D, e: D, n: int) -> None:
    for i in range(1,n):
        e[i-1] = e[i]
    e[n-1] = 0.0
    f: float = 0.0
    scale: float = 0.0
    for l in range(n):
        scale = mx(scale,abs(d[l])+abs(e[l]))
        tol: float = 2.220446049250313e-16*scale
        m: int = l
        while m < n-1 and abs(e[m]) > tol:
            m += 1
        if m > l:
            for iterations in range(100):
                g: float = d[l]
                p: float = (d[l+1]-g)/(2.0*e[l])
                r: float = hypot(p,1.0)
                if p < 0.0:
                    r = -r
                d[l] = e[l]/(p+r)
                d[l+1] = e[l]*(p+r)
                dl: float = d[l+1]
                h: float = g-d[l]
                for i in range(l+2,n):
                    d[i] -= h
                f += h
                p = d[m]
                c: float = 1.0
                c2: float = c
                c3: float = c
                el1: float = e[l+1]
                s: float = 0.0
                s2: float = 0.0
                for i in range(m-1,l-1,-1):
                    c3 = c2
                    c2 = c
                    s2 = s
                    g = c*e[i]
                    h = c*p
                    r = hypot(p,e[i])
                    e[i+1] = s*r
                    s = e[i]/r
                    c = p/r
                    p = c*d[i]-s*g
                    d[i+1] = h+s*(c*g+s*d[i])
                    rotate_columns(v,n,i,c,s)
                p = -s*s2*c3*el1*e[l]/dl
                e[l] = s*p
                d[l] = c*p
                if abs(e[l]) <= tol:
                    break
        d[l] += f
        e[l] = 0.0

def unit_embedding(sq: D, n: int, k: int) -> D:
    v: D = dnew(n*n)
    d: D = dnew(n)
    e: D = dnew(n)
    deg: D = dnew(n)
    u: D = dnew(n*k)
    for i in range(n):
        for j in range(n):
            if j != i:
                w: float = exp(-0.5*sq[i*n+j])
                v[i*n+j] = w
                deg[i] += w
    for i in range(n):
        v[i*n+i] = 1.0
        for j in range(i+1,n):
            w: float = -v[i*n+j]/sqrt(deg[i]*deg[j])
            v[i*n+j] = w
            v[j*n+i] = w
    householder(v,d,e,n)
    ql(v,d,e,n)
    for j in range(k):
        best: int = 0
        for i in range(1,n):
            if d[i] < d[best]:
                best = i
        d[best] = 1e100
        for i in range(n):
            u[i*k+j] = v[i*n+best]
    for i in range(n):
        s: float = 0.0
        for j in range(k):
            a: float = u[i*k+j]
            s += a*a
        s = sqrt(s)
        for j in range(k):
            u[i*k+j] /= s
    dropd(v)
    dropd(d)
    dropd(e)
    dropd(deg)
    return u

def distance(x: D, y: D, p: int, q: int, d: int) -> float:
    s: float = 0.0
    for j in range(d):
        v: float = x[p+j]-y[q+j]
        s += v*v
    return s

def cluster(x: D, n: int, k: int) -> int:
    centers: D = dnew(k*k)
    near: D = dnew(n)
    labels: J = jnew(n)
    ct: J = jnew(k)
    canon: J = jnew(k)
    rng: int = pm(18)
    row: int = rng%n
    for i in range(n):
        near[i] = 1e100
        labels[i] = -1
    for i in range(k):
        for j in range(k):
            centers[i*k+j] = x[row*k+j]
        mass: float = 0.0
        for j in range(n):
            near[j] = mn(near[j],distance(x,centers,j*k,i*k,k))
            mass += near[j]
        rng = pm(rng)
        left: float = F(rng)/2147483647.0*mass
        for j in range(n):
            if near[j] > 0.0:
                row = j
                if left < near[j]:
                    break
                left -= near[j]
    for step in range(31):
        moved: int = 0
        for i in range(n):
            idx: int = 0
            best: float = distance(x,centers,i*k,0,k)
            for j in range(1,k):
                v: float = distance(x,centers,i*k,j*k,k)
                if v < best:
                    idx = j
                    best = v
            if labels[i] != idx:
                moved = 1
            labels[i] = idx
        if moved == 0 or step == 30:
            break
        for i in range(k*k):
            centers[i] = 0.0
        for i in range(k):
            ct[i] = 0
        for i in range(n):
            idx: int = labels[i]
            ct[idx] += 1
            for j in range(k):
                centers[idx*k+j] += x[i*k+j]
        for i in range(k):
            if ct[i] > 0:
                for j in range(k):
                    centers[i*k+j] /= F(ct[i])
    for i in range(k):
        canon[i] = -1
    nxt: int = 0
    h: int = 0
    for i in range(n):
        j: int = labels[i]
        if canon[j] == -1:
            canon[j] = nxt
            nxt += 1
        h = (h*131+canon[j]+1)%2147483647
    dropd(centers)
    dropd(near)
    dropj(labels)
    dropj(ct)
    dropj(canon)
    return h

def metric(x: D, seed: D, check: J) -> None:
    sq: D = squared(x,250,16)
    u: D = unit_embedding(sq,250,5)
    check[0] = cluster(u,250,5)
    for i in range(250*250):
        sq[i] = sqrt(sq[i])
    smacof(sq,seed,250,check)
    dropd(sq)
    dropd(u)
