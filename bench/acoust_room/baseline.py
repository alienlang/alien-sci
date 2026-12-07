"""NumPy baseline for the matched image-source, duct, and two-bin MUSIC workloads."""
import sys
import time
import numpy as np

PI = 3.141592653589793


def rir():
    """Signed Manhattan lattice, followed by additive 16-tap Hann sinc scatter."""
    k = np.asarray([(i, j, z) for i in range(-12, 13)
                    for j in range(abs(i)-12, 13-abs(i))
                    for z in range(abs(i)+abs(j)-12, 13-abs(i)-abs(j))])
    size = np.array([8., 6., 4.])
    s, p = np.array([1.27, 2.31, 1.89]), np.array([5.31, 3.81, 2.3])
    coeff = np.array([[.71, .87], [.66, .74], [.70, .82]])
    n = np.abs(k)
    low = (n + (k < 0)) // 2
    delta = np.where(k & 1, (k+1)*size-(s+p), k*size+(s-p))
    scale = np.max(np.abs(delta), axis=1)
    reduced = delta / scale[:, None]
    d = scale * np.sqrt(np.sum(reduced*reduced, axis=1))
    delay = d / 343 * 48000
    g = coeff[:, 0]**low * coeff[:, 1]**(n-low)
    g = g[:, 0] * g[:, 1] * g[:, 2] / (4*PI*d)
    base = delay.astype(np.int64)
    offset = np.arange(-7, 9)
    indices = base[:, None] + offset
    u = delay-base
    x = offset[None, :]-u[:, None]
    s = (np.sin(PI*np.minimum(u, 1-u))/PI)[:, None]*np.where(offset & 1, 1., -1.)
    sinc = np.divide(s, x, out=np.ones_like(x), where=x != 0)
    v = g[:, None]*sinc*(.5*(1+np.cos(PI*x/8)))
    out = np.zeros(16384)
    valid = (delay[:, None] <= 16383) & (indices >= 0) & (indices < 16384)
    np.add.at(out, indices[valid], v[valid])
    return out


def duct():
    """Sweep the same homogeneous lossless cascade for all 4,000 points."""
    f = 50 + .75*np.arange(4000)
    z0 = 343/.02
    a, b, c, d, scale = np.ones(4000), np.zeros(4000), np.zeros(4000), np.ones(4000), np.ones(4000)
    for j in range(8):
        stub = j == 3
        length, area = (.217, .009) if stub else (.075+.011*j, .02+.001*j)
        z = 343/area
        phase = (f/(343/(4*length)))*(PI/2)
        x, y = np.cos(phase), np.sin(phase)
        aa, bb, cc, dd, ss = ((np.abs(x), 0, np.where(x < 0, -y, y)/z, np.abs(x), np.abs(x))
                              if stub else (x, z*y, y/z, x, 1))
        a, b, c, d, scale = a*aa-b*cc, a*bb+b*dd, c*aa+d*cc, -c*bb+d*dd, scale*ss
    return 20*np.log10(.5*np.hypot(a+d, b/z0+c*z0)/scale)


def gcc(frame, channel):
    """Hermitian phase-only spectrum, 4x zero padding, and a three-point peak fit."""
    i = np.arange(1024)
    x = (((i*11939) ^ (i*i*733+frame*517)) & 1023)/512.-1
    d = 5+(3*frame+2*channel) % 13
    y = .74*x[(i-d) & 1023]+.26*x[(i-d-1) & 1023]
    a, b = np.fft.rfft(x), np.fft.rfft(y)
    z = a.conj()*b
    m = np.abs(z)
    p = np.divide(z, m, out=np.zeros_like(z), where=m > 1e-12*np.max(np.abs(a)*np.abs(b)))
    p[-1] *= .5
    corr = np.fft.irfft(p, n=4096)
    win = np.arange(-128,129)
    k = win[np.argmax(corr[win])]
    if abs(k) == 128:
        return k/4.
    l, mid, r = corr[np.array([k-1, k, k+1])]
    return (k+.5*(l-r)/((l-mid)+(r-mid)))/4.


def music(frame, f):
    """MUSIC via rank-two modified Gram-Schmidt and a complementary projector."""
    i = .085*np.arange(8)
    k = 2*PI*(f/343)
    a = np.exp(1j*k*i*(-.194 + .001*(frame % 7)))
    b = np.exp(1j*k*i*(.257 - .001*(frame % 5)))
    p, q = a+.25*b, .4*a-.7*b
    p /= np.linalg.norm(p)
    q -= p*np.vdot(p,q)
    q /= np.linalg.norm(q)
    look = np.exp((1j*k)*(-.5+.025*np.arange(41))[:, None]*i)
    look -= (look @ p.conj())[:, None]*p
    look -= (look @ q.conj())[:, None]*q
    return 1/np.maximum(1e-28, np.sum(np.abs(look)**2, axis=1))


def array():
    """Fifty short frames with seven broadband delays and two eight-microphone spectral bins."""
    out = np.empty((50,89))
    for i in range(50):
        for channel in range(7):
            out[i,channel] = gcc(i, channel)
        out[i,7:48] = music(i,950)
        out[i,48:] = music(i,1700)
    return out.ravel()


if __name__ == '__main__':
    work = {'rir':rir,'duct':duct,'array':array}[sys.argv[1]]
    start = time.perf_counter_ns()
    out = work()
    elapsed = (time.perf_counter_ns()-start)*1e-6
    if not np.isfinite(out).all():
        raise ValueError('nonfinite result')
    q = out/(1+np.abs(out))*1e7
    h = 2166136261
    for v in np.trunc(q+np.copysign(.5,q)).astype(np.int32):
        h = ((h ^ int(v))*16777619) & 0xffffffff
    print(f'{elapsed:.9f} {h}')
