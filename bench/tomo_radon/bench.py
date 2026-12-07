"""NumPy binary64 CSR, zero-padded FFT ramp, and matched-transpose Poisson EM."""
import math
import struct
import sys
import time
from pathlib import Path

import numpy as np


def datum(n):
    return 0.125 + ((313 * np.arange(n, dtype=np.int64) + 17) % 997) / 997.0


class Plan:
    def __init__(self, path):
        self.buf = Path(path).read_bytes()
        self.nx, self.nd, self.nv, nz = struct.unpack_from('<IIII', self.buf)
        self.n, self.nr = self.nx**2, self.nd * self.nv
        self.offset = np.frombuffer(self.buf, '<u4', self.nr + 1, 16)
        self.idx = np.frombuffer(self.buf, '<u4', nz, 16 + 4*(self.nr + 1)).astype(np.intp)
        end = 16 + 4*(self.nr + 1 + nz)
        self.w = np.frombuffer(self.buf, '<f8', nz, (end + 7) & ~7)
        if (self.offset[0] != 0 or self.offset[-1] != self.w.size
                or (self.offset[:-1] > self.offset[1:]).any() or (self.idx >= self.n).any()
                or not np.isfinite(self.w).all() or (self.w <= 0).any()):
            raise ValueError('invalid plan')
        self.ridx = np.repeat(np.arange(self.nr, dtype=np.intp), np.diff(self.offset))
        self.idx.flags.writeable = self.ridx.flags.writeable = False

    def forward(self, x):
        if not np.isfinite(x).all():
            raise ValueError('invalid image')
        y = np.bincount(self.ridx, self.w*x[self.idx], minlength=self.nr)
        if not np.isfinite(y).all():
            raise ValueError('projection overflow')
        return y

    def back(self, y):
        if not np.isfinite(y).all():
            raise ValueError('invalid sinogram')
        x = np.bincount(self.idx, self.w*y[self.ridx], minlength=self.n)
        if not np.isfinite(x).all():
            raise ValueError('projection overflow')
        return x

    def mlem(self, y):
        x = np.ones(self.n)
        sens = self.back(np.ones(self.nr))
        for _ in range(20):
            pred = self.forward(x)
            if np.any((y > 0) & (pred <= 0)):
                raise ValueError('zero support')
            ratio = np.divide(y, pred, out=np.zeros_like(y), where=y != 0)
            x *= np.divide(self.back(ratio), sens, out=np.zeros_like(x), where=sens > 0)
        return x


def fbp(y):
    nx, nd, nv, n = 128, 185, 180, 512
    d = 2/nx
    impulse = np.zeros(n)
    lag = np.arange(1, nd, 2)
    impulse[0] = 0.25/d
    impulse[lag] = impulse[-lag] = -1.0/(d*(np.pi*lag)**2)
    v = np.fft.irfft(np.fft.rfft(y.reshape(nv, nd), n=n, axis=1) * np.fft.rfft(impulse).real, n=n, axis=1)[:, :nd]
    a = np.arange(nv) * (np.pi/nv)
    grid = d * (np.arange(nx) - 0.5*(nx-1))
    x, y = np.tile(grid, nx), np.repeat(grid, nx)
    z = np.zeros(nx*nx)
    # Preserve the view accumulation order while interpolating all pixels of a view together.
    for j, (c, s) in enumerate(zip(np.cos(a), np.sin(a))):
        q = 0.5*(nd-1) + (x*c + y*s)/d
        z += np.interp(q, np.arange(-1, nd+1), np.pad(v[j], 1), left=0.0, right=0.0)*(np.pi/nv)
    return z


def checksum(x):
    h = 2166136261
    for q in np.floor(x*8192+0.5).astype(np.int32):
        h = ((h ^ int(q)) * 16777619) & 0xffffffff
    return h


def main(directory, mode):
    if mode == 'fbp':
        y = datum(185*180)
        run = lambda: fbp(y)
    else:
        p = Plan(Path(directory) / f'{mode}.bin')
        x = datum(p.n)
        if mode == 'forward':
            run = lambda: p.forward(x)
        elif mode == 'mlem':
            y = p.forward(x)
            run = lambda: p.mlem(y)
        else:
            raise ValueError(mode)
    run()
    start = time.perf_counter_ns()
    out = run()
    ns = time.perf_counter_ns() - start
    print(f'CHECK {checksum(out)} {out.size} {ns}')


if __name__ == '__main__':
    main(*sys.argv[1:])
