"""Packed NumPy buffers and scalar radial sweep, visibility walk and Lloyd kernels."""
import math
import time
from fractions import Fraction

import numpy as np

MASK = (1 << 32) - 1


def cloud(n, seed):
    p = memoryview(np.empty(2*n, dtype=np.float64))
    for i in range(2*n):
        seed = (seed*1664525 + 1013904223) & MASK
        p[i] = seed / 4294967296
    return p


def turn(p, a, b, c):
    a, b, c = 2*a, 2*b, 2*c
    ax, ay, bx, by, x, y = p[a], p[a+1], p[b], p[b+1], p[c], p[c+1]
    l, r = (ax-x)*(by-y), (ay-y)*(bx-x)
    d, lim = l-r, 3.3306690738754716e-16*(abs(l)+abs(r))
    if abs(d) > lim:
        return d
    ax, ay, bx, by, x, y = map(Fraction, (ax, ay, bx, by, x, y))
    return (ax-x)*(by-y)-(ay-y)*(bx-x)


def illegal(p, a, b, c, d):
    a, b, c, d = 2*a, 2*b, 2*c, 2*d
    x, y = p[d], p[d+1]
    ax, ay, bx, by, cx, cy = p[a]-x, p[a+1]-y, p[b]-x, p[b+1]-y, p[c]-x, p[c+1]-y
    al, bl, cl = ax*ax+ay*ay, bx*bx+by*by, cx*cx+cy*cy
    u, v, w, z, t, s = bx*cy, cx*by, cx*ay, ax*cy, ax*by, bx*ay
    det = al*(u-v)+bl*(w-z)+cl*(t-s)
    lim = 1.1102230246251577e-15*(al*(abs(u)+abs(v))+bl*(abs(w)+abs(z))+cl*(abs(t)+abs(s)))
    if abs(det) > lim:
        return det > 0
    ax, ay, bx, by, cx, cy, x, y = map(Fraction, (p[a],p[a+1],p[b],p[b+1],p[c],p[c+1],x,y))
    ax, ay, bx, by, cx, cy = ax-x, ay-y, bx-x, by-y, cx-x, cy-y
    return ((ax*ax+ay*ay)*(bx*cy-by*cx) + (bx*bx+by*by)*(cx*ay-cy*ax) + (cx*cx+cy*cy)*(ax*by-ay*bx)) > 0


def radial_order(keys):
    """Count/scatter into equal-width buckets, then stably sort each bucket."""
    n = len(keys)
    nb = min(n//2, 1048576)
    lo, hi = min(keys), max(keys)
    scale = nb/(hi-lo) if hi>lo else 0.0
    buckets = memoryview(np.empty(n, dtype=np.int32))
    offsets = memoryview(np.zeros(nb+1, dtype=np.int32))
    for i, k in enumerate(keys):
        b = min(nb-1, max(0, int((k-lo)*scale)))
        buckets[i] = b
        offsets[b+1] += 1
    for b in range(nb):
        offsets[b+1] += offsets[b]
    cursor = memoryview(np.array(offsets, copy=True))
    ids = memoryview(np.empty(n, dtype=np.int32))
    for i, b in enumerate(buckets):
        ids[cursor[b]] = i
        cursor[b] += 1
    for b in range(nb):
        start, end = offsets[b], offsets[b+1]
        if end-start > 48:
            for j, i in enumerate(sorted(ids[start:end], key=keys.__getitem__), start):
                ids[j] = i
        else:
            for j in range(start+1, end):
                i, k = ids[j], j
                while k>start and keys[ids[k-1]]>keys[i]:
                    ids[k] = ids[k-1]
                    k -= 1
                ids[k] = i
    return ids


def seed(p):
    x, y = p[::2], p[1::2]
    n = len(x)
    ox, oy = (min(x)+max(x))*0.5, (min(y)+max(y))*0.5
    dist = lambda i, a, b: (x[i]-a)*(x[i]-a)+(y[i]-b)*(y[i]-b)
    a = min(range(n), key=lambda i: dist(i, ox, oy))
    ox, oy = x[a], y[a]
    b = min((i for i in range(n) if dist(i, ox, oy)>0), key=lambda i: dist(i, ox, oy))
    ux, uy = x[b]-ox, y[b]-oy

    def center(vx, vy):
        u, v, det = ux*ux+uy*uy, vx*vx+vy*vy, ux*vy-uy*vx
        if det == 0.0:
            return math.inf, math.inf
        q = 0.5/det
        return (vy*u-uy*v)*q, (ux*v-vx*u)*q

    def radius(i):
        w, z = center(x[i]-ox,y[i]-oy)
        return w*w+z*z

    c = min((i for i in range(n) if i not in (a,b)), key=radius)
    cx, cy = center(x[c]-ox,y[c]-oy)
    assert math.isfinite(cx)
    if turn(p,a,b,c)<0:
        b,c=c,b
    cx,cy=cx+ox,cy+oy
    keys = memoryview(np.fromiter((dist(i,cx,cy) for i in range(n)),dtype=np.float64,count=n))
    return a,b,c,cx,cy,radial_order(keys)


def mesh(p):
    a,b,c,cx,cy,ids=seed(p)
    n=len(p)//2
    tr=memoryview(np.empty(3*(2*n-5),dtype=np.int32))
    h=memoryview(np.empty(len(tr),dtype=np.int32))
    prev,nxt,ht=(memoryview(np.empty(n,dtype=np.int32)) for _ in range(3))
    size=math.isqrt(n-1)+1
    idx=memoryview(np.full(size,-1,dtype=np.int32))
    stack=[]
    e0=a
    used=0

    def key(i):
        x,y=p[2*i]-cx,p[2*i+1]-cy
        den=abs(x)+abs(y)
        if not den:
            return 0
        q=x/den
        return int((3-q if y>0 else 1+q)*0.25*size)%size

    def link(i,j):
        h[i]=j
        if j>=0: h[j]=i

    def add(a,b,c,i,j,k):
        nonlocal used
        e=used
        tr[e],tr[e+1],tr[e+2]=a,b,c
        link(e,i);link(e+1,j);link(e+2,k)
        used+=3
        return e

    def flip(i):
        while True:
            j=h[i]
            ir=i-i%3+(i+2)%3
            if j>=0:
                il=i-i%3+(i+1)%3
                jl=j-j%3+(j+2)%3
                if illegal(p,tr[ir],tr[i],tr[il],tr[jl]):
                    tr[i],tr[j]=tr[jl],tr[ir]
                    k=h[jl]
                    if k<0:
                        e=e0
                        while ht[e]!=jl:
                            e=prev[e]
                            assert e!=e0
                        ht[e]=i
                    link(i,k);link(j,h[ir]);link(ir,jl)
                    stack.append(j-j%3+(j+1)%3)
                    continue
            if not stack:
                return ir
            i=stack.pop()

    nxt[a],nxt[b],nxt[c]=b,c,a
    prev[a],prev[b],prev[c]=c,a,b
    ht[a],ht[b],ht[c]=0,1,2
    idx[key(a)],idx[key(b)],idx[key(c)]=a,b,c
    add(a,b,c,-1,-1,-1)
    for i in ids:
        if i in (a,b,c):
            continue
        k=key(i)
        for j in range(size):
            start=idx[(k+j)%size]
            if start>=0 and start!=nxt[start]:
                break
        e=start=prev[e0 if start<0 else start]
        while turn(p,i,e,nxt[e])>=0:
            e=nxt[e]
            if e==start:
                e=-1
                break
        if e<0:
            continue
        t=add(e,i,nxt[e],-1,-1,ht[e]);ht[i]=flip(t+2);ht[e]=t
        u=nxt[e]
        while turn(p,i,u,nxt[u])<0:
            z=nxt[u];ht[i]=flip(add(u,i,z,ht[i],-1,ht[u])+2);nxt[u]=u;u=z
        if e==start:
            while turn(p,i,prev[e],e)<0:
                z=prev[e];t=add(z,i,e,-1,ht[e],ht[z]);flip(t+2);ht[z]=t;nxt[e]=e;e=z
        e0=prev[i]=e
        nxt[e]=prev[u]=i
        nxt[i]=u
        idx[key(i)],idx[key(e)]=i,e
    return tr[:used],h[:used]


def after(e):
    return e-2 if e%3==2 else e+1


def fingerprint(f,e):
    x,y,z=f[e],f[e+1],f[e+2]
    a,c=min(x,y,z),max(x,y,z)
    return (2654435761*a+2246822519*(x+y+z-a-c)+3266489917*c)&MASK


def locate(p,f,h,q,ids):
    start=0
    nf=len(f)//3
    for i in range(len(ids)):
        x,y=q[2*i],q[2*i+1]
        e,left=start,nf
        if e>=0:
            assert left>0
            left-=1
            a0,a1,a2=2*f[e],2*f[e+1],2*f[e+2]
            v0x,v0y=p[a0]-x,p[a0+1]-y
            v1x,v1y=p[a1]-x,p[a1+1]-y
            v2x,v2y=p[a2]-x,p[a2+1]-y
            if v0x*v1y<v0y*v1x:
                side,ax,ay,bx,by=e,v0x,v0y,v1x,v1y
            elif v1x*v2y<v1y*v2x:
                side,ax,ay,bx,by=e+1,v1x,v1y,v2x,v2y
            elif v2x*v0y<v2y*v0x:
                side,ax,ay,bx,by=e+2,v2x,v2y,v0x,v0y
            else:
                side=-1
            while side>=0:
                entry=h[side]
                if entry<0:
                    e=-1
                    break
                assert left>0
                left-=1
                r=entry%3
                e=entry-r
                wc=2*f[e+2 if r==0 else (e if r==1 else e+1)]
                cx,cy=p[wc]-x,p[wc+1]-y
                if r==0:
                    if ax*cy<ay*cx: side,bx,by=e+1,cx,cy
                    elif cx*by<cy*bx: side,ax,ay=e+2,cx,cy
                    else: side=-1
                elif r==1:
                    if cx*by<cy*bx: side,ax,ay=e,cx,cy
                    elif ax*cy<ay*cx: side,bx,by=e+2,cx,cy
                    else: side=-1
                else:
                    if ax*cy<ay*cx: side,bx,by=e,cx,cy
                    elif cx*by<cy*bx: side,ax,ay=e+1,cx,cy
                    else: side=-1
        ids[i]=e
        if e>=0:
            start=e


def clip(p,q,n,x,y):
    k=0.5*(x*x+y*y)
    ax,ay=p[2*n-2],p[2*n-1]
    s=ax*x+ay*y-k
    j=0
    for i in range(0,2*n,2):
        bx,by=p[i],p[i+1]
        t=bx*x+by*y-k
        if (s>0)!=(t>0):
            u=s/(s-t)
            q[j],q[j+1]=ax+u*(bx-ax),ay+u*(by-ay);j+=2
        if t<=0:
            q[j],q[j+1]=bx,by;j+=2
        ax,ay,s=bx,by,t
    assert j>=6
    return j//2


def lloyd_pass(p):
    f,h=mesh(p)
    n=len(p)//2
    head=memoryview(np.full(n,-1,dtype=np.int32))
    link,other=(memoryview(np.empty(2*len(f),dtype=np.int32)) for _ in range(2))
    for i,a in enumerate(f):
        if h[i]<i:
            b,j=f[after(i)],2*i
            other[j],link[j],head[a]=b,head[a],j
            other[j+1],link[j+1],head[b]=a,head[b],j+1
    a,b=(memoryview(np.empty(2*(n+4),dtype=np.float64)) for _ in range(2))
    out=memoryview(np.empty_like(p))
    area=energy=0.0
    for i in range(n):
        x,y=p[2*i],p[2*i+1]
        a[0],a[1],a[2],a[3],a[4],a[5],a[6],a[7]=-x,-y,1-x,-y,1-x,1-y,-x,1-y
        j,k=head[i],4
        while j>=0:
            u=2*other[j];k=clip(a,b,k,p[u]-x,p[u+1]-y);a,b=b,a;j=link[j]
        ax,ay=a[2*k-2],a[2*k-1]
        z=mx=my=en=0.0
        for j in range(0,2*k,2):
            u,w=a[j],a[j+1];d=ax*w-ay*u
            z+=d;mx+=d*(ax+u);my+=d*(ay+w)
            en+=d*((ax*ax+ax*u+u*u)+(ay*ay+ay*w+w*w));ax,ay=u,w
        area+=z/2;energy+=en/12
        out[2*i],out[2*i+1]=x+mx/(3*z),y+my/(3*z)
    return out,area,energy


def main():
    n,v=50000,2000
    p,q=cloud(n,1207),cloud(n,7769)
    ids=memoryview(np.empty(n,dtype=np.int32))
    start=time.perf_counter_ns();f,h=mesh(p);a=time.perf_counter_ns()-start
    tri=sum(fingerprint(f,i) for i in range(0,len(f),3))&MASK
    start=time.perf_counter_ns();locate(p,f,h,q,ids);b=time.perf_counter_ns()-start
    acc=2166136261
    for i in ids:
        acc=((acc^(0 if i<0 else fingerprint(f,i)))*16777619)&MASK
    s,energy=cloud(v,9347),math.inf
    start=time.perf_counter_ns()
    for _ in range(11):
        s,area,en=lloyd_pass(s);assert en<energy;energy=en
    c=time.perf_counter_ns()-start
    print(f'{a} {b} {c} {len(f)//3}:{tri} {n}:{acc} {v}:{round(area*1e12)}:{round(energy*1e12)}')


if __name__=='__main__':
    main()
