"""Batched NumPy port; operates on the same independent binary64 fixture points."""
from time import perf_counter_ns
import numpy as np


def mm(a, b, c, d, scale):
    return d + (c + scale * (a @ b))


def flow(m, h):
    n = m.shape[1]
    norm = n * (h * np.max(np.abs(m), axis=(1, 2)))
    shifts = np.zeros(len(h), dtype=np.int64)
    changing = norm >= .125
    while np.any(changing):
        shifts[changing] += 1
        norm[changing] *= .5
        changing = norm >= .125
    x = m * np.ldexp(h, -shifts)[:, None, None]
    e, avg, term = x.copy(), .5*x, x
    for j in range(2, 13):
        term = (term @ x) * (1/j)
        e += term
        avg += term * (1/(j+1))
    for j in range(shifts.max(initial=0)):
        k = np.flatnonzero(shifts > j)
        z, a = e[k], avg[k]
        avg[k] = mm(a, z, a, .5*z, .5)
        e[k] = mm(z, z, z, z, 1.)
    return e, avg


def solve(a):
    n = a.shape[1]
    x = np.zeros((len(a), n-1))
    idx = np.arange(len(a))
    for j in range(n-1):
        p = j + np.argmax(np.abs(a[:, j:n-1, j]), axis=1)
        row = a[:, j, j:].copy()
        a[:, j, j:] = a[idx, p, j:]
        a[idx, p, j:] = row
        for i in range(j+1, n-1):
            f = a[:, i, j] / a[:, j, j]
            a[:, i, j+1:] -= f[:, None] * a[:, j, j+1:]
    for i in range(n-2, -1, -1):
        v = -a[:, i, -1].copy()
        for j in range(i+1, n-1):
            v -= a[:, i, j] * x[:, j]
        x[:, i] = v / a[:, i, i]
    return x


def adv(a, x):
    return x + (a[:, :-1, :-1] @ x[:, :, None])[:, :, 0] + a[:, :-1, -1]


def orbit(a, b, e, d, q, fs, dcm):
    dt = np.maximum(0, 1-d-q) if dcm else np.zeros_like(d)
    bf, ef = flow(b, q/fs), flow(e, dt/fs)
    ab = mm(bf[0], a[0], a[0], bf[0], 1.)
    sepic = b.shape[1] == 5
    if dcm:
        ab = mm(ef[0], ab, ab, ef[0], 1.)
        row = int(sepic)
        ab[:, row, :] = 0
        ab[:, row, :row+1] = 1
    x = solve(ab)
    y = adv(a[0], x)
    z = adv(bf[0], y)
    return z[:, 0]+(z[:, 1] if sepic else 0), y[:, 0]+(y[:, 1] if sepic else 0), x, y, z, bf[1], ef[0], ef[1], dt


def mean(a, p, d, q, use):
    x, y, z, bf, e, ef, dt = (v[use] for v in p[2:])
    zi = z.copy()
    sepic = x.shape[1] == 4
    zi[:, int(sepic)] = -zi[:, 0] if sepic else 0
    last = np.where(dt[:, None]>0, adv(e, zi), z)
    if np.any(np.abs(last-x)>=1e-13):
        raise ArithmeticError("orbit closure")
    return d[use]*adv(a[1][use], x)[:, -1] + (q[use]*adv(bf, y)[:, -1] + dt*adv(ef, zi)[:, -1])


def dcm_orbit(a, b, e, d, fs):
    lo, hi = np.zeros_like(d), 1-d
    fl, fh = orbit(a, b, e, d, lo, fs, True)[0], orbit(a, b, e, d, hi, fs, True)[0]
    v, q, x = np.zeros_like(d), np.zeros_like(d), np.zeros_like(d)
    active = np.arange(len(d))
    for left in range(64, -1, -1):
        if active.size == 0:
            return v, q, x
        l, h, lf, hf = lo[active], hi[active], fl[active], fh[active]
        g = l + (h-l)*(lf/(lf-hf))
        u = np.where((left % 4 != 0) & (g > l) & (g < h), g, l+.5*(h-l))
        ci = (a[0][active], a[1][active])
        p = orbit(ci, b[active], e[active], d[active], u, fs[active], True)
        f, yp, xx = p[0], p[1], p[2][:, 0]
        done = np.abs(f) <= 1.5e-15*np.maximum(1, np.abs(yp))
        v[active[done]], q[active[done]], x[active[done]] = mean(ci, p, d[active], u, done), u[done], xx[done]
        up = ~done & (f > 0)
        down = ~done & ~up
        lo[active[up]], fl[active[up]] = u[up], f[up]
        hi[active[down]], fh[active[down]] = u[down], f[down]
        active = active[~done]
    raise ArithmeticError("unresolved diode event")


def conv(i):
    out = np.empty(len(i))
    for k in range(4):
        idx = i[k::4]
        vin, d, fs = 5+(idx%13)*.0625, .25+(idx%131)/512, 45000+(idx%19)*250
        load = np.where(idx//4%5 == 0, 240+idx%31, 8+(idx%23)*.25)
        l, c, ct = .00022, .00033, .00015
        q, kk = 1-d, 2*((l/2 if k == 3 else l)/load*fs)
        kc = q if k == 0 else d*(q*q) if k == 1 else q*q
        if k == 0:
            ratio = np.where(kk >= kc, d, 2/(1+np.sqrt(1+4*kk/(d*d))))
        elif k == 1:
            ratio = np.where(kk >= kc, 1/q, .5*(1+np.sqrt(1+4*(d*d)/kk)))
        else:
            ratio = np.where(kk >= kc, d/q, d/np.sqrt(kk))
        inv, ic, g, u = 1/l, 1/c, -(1/c)/load, vin/l
        n = 5 if k == 3 else 3
        a, b, e = (np.zeros((len(idx), n, n)) for _ in range(3))
        if k == 3:
            a[:, 0, 4], a[:, 1, 2], a[:, 2, 1], a[:, 3, 3] = u, inv, -1/ct, g
            b[:, 0, 2], b[:, 0, 3], b[:, 0, 4], b[:, 1, 3] = -inv, -inv, u, -inv
            b[:, 2, 0], b[:, 3, 0], b[:, 3, 1], b[:, 3, 3] = 1/ct, ic, ic, g
            e[:, 0, 2], e[:, 0, 4], e[:, 1, 2], e[:, 1, 4] = -1/(l+l), vin/(l+l), 1/(l+l), -vin/(l+l)
            e[:, 2, 0], e[:, 3, 3] = 1/ct, g
        else:
            a[:, 0, 1], a[:, 0, 2], a[:, 1, 0], a[:, 1, 1] = -inv if k == 0 else 0, u, ic if k == 0 else 0, g
            b[:, 0, 1], b[:, 0, 2], b[:, 1, 0], b[:, 1, 1] = -inv, u if k == 1 else 0, ic, g
            e[:, 1, 1] = g
        f = flow(a, d/fs)
        p = orbit(f, b, e, d, q, fs, False)
        x, ccm = p[2][:, 0].copy(), p[0] >= 0
        v = np.empty_like(d)
        v[ccm] = mean(f, p, d, q, ccm)
        use = ~ccm
        v[use], q[use], x[use] = dcm_orbit((f[0][use], f[1][use]), b[use], e[use], d[use], fs[use])
        out[k::4] = ratio*vin+(2*v+(4*q+(np.abs(x)+ccm)))
    return out


def pwm(i):
    t, amp = 6.283185307179586*((i+.25)/50000), .25+.002*(i%127)
    a, b = amp*np.cos(t), amp*np.sin(t)
    s = np.maximum(np.abs(a), np.abs(b))
    x, y = a/s, .8660254037844386*(b/s)
    v, w = -.5*x+y, -.5*x-y
    hi, lo = np.maximum(x, np.maximum(v,w)), np.minimum(x,np.minimum(v,w))
    gain = np.minimum(s, 1/(hi-lo))
    offset = .5*(1-gain*(hi-lo))
    u,j,k = offset+gain*(x-lo),offset+gain*(v-lo),offset+gain*(w-lo)
    sector = np.where(x>=v,np.where(v>=w,1,np.where(x>=w,6,5)),np.where(x>=w,2,np.where(v>=w,3,4)))
    ra,rb,rc = u-.5,j-.5,k-.5
    al = (2/3)*ra-((1/3)*rb+(1/3)*rc)
    be = .5773502691896258*rb-.5773502691896258*rc
    z = (1/3)*ra+(1/3)*rb+(1/3)*rc
    co,si = np.cos(.2+.5*t),np.sin(.2+.5*t)
    d,q = co*al+si*be,co*be-si*al
    ial, ibe = co*d-si*q, co*q+si*d
    back = z-.5*ial+.8660254037844386*ibe
    ba, bc = z+ial, z-.5*ial-.8660254037844386*ibe
    if any(np.any(np.abs(x-y)>=1e-14) for x,y in [(al,a),(be,b),(back,rb),(ba,ra),(bc,rc)]):
        raise ArithmeticError("inverse mismatch")
    return u+2*j+3*k+.08*sector+.3*d+.7*q+.03*back


def hyp(x,y):
    a,b=np.abs(x),np.abs(y)
    h=np.maximum(a,b)
    r=np.divide(np.minimum(a,b),h,out=np.zeros_like(h),where=h!=0)
    return h*np.sqrt(1+r*r)


def volt(w,d,q): return hyp(.12*d-w*(.008*q),.12*q+w*(.004*d+.09))
def cq(d): return np.sqrt(np.maximum(0,30-np.abs(d)))*np.sqrt(30+np.abs(d))
def fac(d): return .09+(.004-.008)*d


def avail(w,d):
    v,s=volt(w,d,0),hyp(.12,w*.008)
    j=((.12/s)*(w*np.abs(fac(d))))/50
    gap=np.maximum(0,((50-v)/50)*(1+v/50))
    root=j+hyp(j,np.sqrt(gap))
    return np.minimum(cq(d),np.divide(gap,root,out=np.zeros_like(gap),where=gap>0)*(50/s))


def obj(w,d): return np.abs(fac(d))*avail(w,d)


def golden(w,a,b):
    lo,hi=.3819660112501051,.6180339887498949
    c,d=a+lo*(b-a),a+hi*(b-a)
    fc,fd=obj(w,c),obj(w,d)
    for _ in range(80):
        valid=(a!=b)&(c!=d)
        if not np.any(valid): break
        up=fc<fd
        pos=np.where(up,c+hi*(b-c),a+lo*(d-a))
        f=obj(w,pos)
        a,b=np.where(valid&up,c,a),np.where(valid&~up,d,b)
        c,d=np.where(valid,np.where(up,d,pos),c),np.where(valid,np.where(up,pos,c),d)
        fc,fd=np.where(valid,np.where(up,fd,f),fc),np.where(valid,np.where(up,f,fc),fd)
    return np.where(fc>fd,c,d)


def envelope(w):
    s=((.004-.008)*30)/.09
    d=np.full_like(w,30*((2*s)/(1+hyp(1,2.8284271247461903*s))))
    q=cq(d)
    k=volt(w,d,q)>50
    u=w[k]
    ws,wf=u*.004,u*.09
    r=hyp(.12,ws)
    bottom,center=wf*(.12/r),(wf/r)*(-ws/r)
    rad=(50/r)*np.sqrt(((50-bottom)/50)*(1+bottom/50))
    a,b,z=np.maximum(-30,center-rad),np.minimum(30,center+rad),-.09/(.004-.008)
    split=(z>a)&(z<b)
    x=golden(u,a,np.where(split,z,b))
    y=golden(u[split],np.full(np.count_nonzero(split),z),b[split])
    x[split]=np.where(obj(u[split],x[split])>obj(u[split],y),x[split],y)
    d[k],q[k]=x,np.where(fac(x)<0,-1,1)*avail(u,x)
    return d,q


def mtpa(goal):
    dl=.004-.008
    base=(goal/6)/.09
    a=np.abs((dl/.09)*base)
    lo,hi=np.zeros_like(a),np.where(a<1,a*a,np.sqrt(a))
    for _ in range(86):
        y=lo+.5*(hi-lo)
        z=1+y
        active=(y!=lo)&(y!=hi)
        if not np.any(active): break
        up=np.sqrt(y)*(z*np.sqrt(z))<a
        lo,hi=np.where(active&up,y,lo),np.where(active&~up,y,hi)
    y=lo+.5*(hi-lo)
    q=base/(1+y)
    return ((dl*q)*q)/(.09*(1+y)),q


def motor(i):
    speed,goal=(i%503).astype(np.float64),1+(i%119)*.09375
    w=4*speed
    d0,q0=mtpa(goal)
    d,q=envelope(w)
    t,amps,v=6*q*fac(d),hyp(d,q),volt(w,d,q)
    if np.any(np.abs(6*q0*fac(d0)-goal)>1e-13) or np.any(amps>30.0000000000001) or np.any(v>50.0000000000001):
        raise ArithmeticError("motor limits")
    p,loss=t*speed,(1.5*.12)*(amps*amps)
    return q0-.5*d0+t+.2*q+.3*(p/(p+loss))


def sweep(f,n):
    i=np.arange(n,dtype=np.int64)
    q=(f(i)*10000+.123456789).astype(np.uint32)
    return int(np.sum((1+i%1021).astype(np.uint32)*q,dtype=np.uint32))


if __name__ == "__main__":
    work = [(conv,20000), (pwm,50000), (motor,15000)]
    warm = [sweep(*job) for job in work]
    timings, checks = [], []
    for job in work:
        start = perf_counter_ns()
        checks.append(sweep(*job))
        timings.append(perf_counter_ns()-start)
    if checks != warm:
        raise ArithmeticError("unstable checksum")
    print(*timings, *checks)
