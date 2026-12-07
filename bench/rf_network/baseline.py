"""NumPy arm: the same kernels, vectorized over independent frequency and angle bins."""
from time import perf_counter_ns
import numpy as np


def pair(re, im):
    out = np.empty(np.broadcast_shapes(np.shape(re), np.shape(im)), dtype=np.complex128)
    out.real = re
    out.imag = im
    return out


def magnitude(z):
    return np.maximum(np.abs(z.real), np.abs(z.imag))


def divide(a, b):
    m = magnitude(b)
    u, v, x, y = b.real/m, b.imag/m, a.real/m, a.imag/m
    q = u*u+v*v
    return pair((x*u+y*v)/q, (y*u-x*v)/q)


def checksum(x):
    lanes = np.ascontiguousarray(x).view(np.float64)
    q = np.floor(100000*lanes+0.5).astype(np.int64)
    return np.sum(q*(np.arange(q.shape[-1], dtype=np.int64)%1021+1))


def star(left, right):
    a,b,c,d = left.T
    e,f,g,h = right.T
    den = 1-d*e
    u,v = divide(c,den),divide(f,den)
    return np.stack((a+b*(e*u), b*v, g*u, h+g*(d*v)), axis=1)


def cascade(size):
    a,b=0.04*0.14,(0.3+0.0004*np.arange(size))*0.14
    e,s,c,u=np.exp(-2*a),np.sin(b),np.cos(b),50/64
    g,f=(1-u)/(1+u), 4*u/((1+u)*(1+u))
    q=pair(1-e+e*(2*(s*s)),e*(2*(s*c)))
    d,p=f+q*(g*g),pair(np.exp(-a)*c,-np.exp(-a)*s)
    r,t=divide(q*g,d),divide(p*f,d)
    base=cur=np.stack((r,t,t,r),axis=1)
    for _ in range(9):
        cur=star(cur,base)
    return int(checksum(cur) & 0xFFFFFFFF)


def convert(s, old, new, mode):
    a=s.transpose(0,2,1)
    ident=np.broadcast_to(np.eye(4), s.shape)
    if mode==0:
        left,right=ident-a,a+ident
    elif mode==1:
        left,right=a,ident
    elif mode==2:
        a=a*(np.sqrt(old)[:,None]*np.sqrt(old)[None,:])
        left,right=a+ident,ident-a
    else:
        q=np.sqrt(old)/np.sqrt(new)
        c,d=0.5*q+0.5/q,0.5*q-0.5/q
        left,right=ident*c+a*d,ident*d+a*c
    aug=np.concatenate((left,right),axis=2)
    scales=np.max(magnitude(aug[:,:,:4]),axis=1)
    idx=np.arange(len(s))
    for k in range(4):
        p=k+np.argmax(magnitude(aug[:,k:,k]),axis=1)
        if not np.all(magnitude(aug[idx,p,k])>1e-15*scales[:,k]):
            raise ArithmeticError('singular pivot')
        aug[idx,k,k:],aug[idx,p,k:]=aug[idx,p,k:],aug[idx,k,k:].copy()
        aug[:,k,k+1:]=divide(aug[:,k,k+1:],aug[:,k,k:k+1])
        for i in range(4):
            if i!=k:
                aug[:,i,k+1:]-=aug[:,i,k:k+1]*aug[:,k,k+1:]
    out=aug[:,:,4:].transpose(0,2,1)
    return out*(np.sqrt(old)[:,None]*np.sqrt(old)[None,:]) if mode==0 else out


def matrix(size):
    old=np.array([40.,50.,60.,70.])
    new=np.array([52.,43.,77.,53.])
    u,v=np.arange(4)[:,None],np.arange(4)[None,:]
    f=np.arange(size)[:,None,None]
    s=pair(np.where(u==v,.21+.00002*f+.025*u,.012*(1+(u+2*v)%5)),.006*(u-v)+.000003*f+.0000007)
    z=convert(s,old,new,0)
    y=convert(z,old,new,1)
    sr=convert(y,old,new,2)
    rn=convert(sr,old,new,3)
    return int(sum(checksum(x.reshape(size,16)) for x in (z,y,sr,rn)) & 0xFFFFFFFF)


def planar(w,theta,phi):
    s=np.sin(theta)
    px=(2*np.pi*0.47)*(s*np.cos(phi)-0.18)
    py=(2*np.pi*0.52)*(s*np.sin(phi)+0.13)
    x,y=pair(np.cos(px),np.sin(px)),pair(np.cos(py),np.sin(py))
    cur=np.ones(len(theta),dtype=np.complex128)
    total=np.zeros_like(cur)
    for j in range(0,256,16):
        p=cur.copy()
        for k in range(16):
            total+=p*w[j+k]
            p*=x
        cur*=y
    return int(checksum(total) & 0xFFFFFFFF)


def main():
    i=np.arange(8100)
    w=0.8+0.005*((np.arange(256)*29)%71)
    theta=np.pi*((i//180)/44)
    phi=2*np.pi*((i%180)/180)
    cascade(5000)
    matrix(2000)
    planar(w,theta,phi)
    start=perf_counter_ns()
    a=cascade(5000)
    mid=perf_counter_ns()
    b=matrix(2000)
    last=perf_counter_ns()
    c=planar(w,theta,phi)
    end=perf_counter_ns()
    print(mid-start,last-mid,end-last,a,b,c)


if __name__ == '__main__':
    main()
