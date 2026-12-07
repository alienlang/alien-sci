"""CPython scalar baseline over native packed binary64 arrays."""

import array
import math
import sys
import time

from geographiclib.geodesic import Geodesic
from kernels import ecef_value, utm_value

WGS = Geodesic.WGS84


def load(path, n):
    with open(path, "rb") as f:
        v = array.array("d")
        v.fromfile(f, n)
        if f.read(1):
            raise ValueError("invalid fixture")
    if sys.byteorder != "little":
        v.byteswap()
    return v


def scan(v, mode, step):
    s = 0.0
    for i in range(0, len(v), step):
        if mode == "inverse":
            g = WGS.Inverse(v[i], v[i+1], v[i+2], v[i+3], Geodesic.ALL)
            s += (g["s12"] + 0.25*g["m12"] + 0.125*(g["azi1"]+2.0*g["azi2"])
                  + 3.0*(g["M12"]+g["M21"]) + 1e-9*g["S12"])
        elif mode == "utm":
            s += utm_value(v[i], v[i+1])
        else:
            s += ecef_value(v[i], v[i+1], v[i+2])
    return s


def quantize(x):
    return int(x / 16.0)


def main():
    mode, fixture, polygon = sys.argv[1:]
    n, step = {"inverse": (50000, 4), "utm": (250000, 2), "ecef": (250000, 3)}[mode]
    v = memoryview(load(fixture, n*step))
    ring = load(polygon, 20000) if mode == "ecef" else None
    k = step*4096
    if not math.isfinite(scan(v[:k], mode, step) + scan(v[k:k*2], mode, step)):
        raise ValueError("invalid warmup")
    start = time.perf_counter_ns()
    s = scan(v, mode, step)
    if ring:
        p = WGS.Polygon()
        for i in range(0, len(ring), 2):
            p.AddPoint(ring[i], ring[i+1])
        _, perimeter, area = p.Compute()
    elapsed = time.perf_counter_ns() - start
    poly = f"{quantize(area*0.001)}:{quantize(perimeter)}" if ring else "-"
    print(f"RESULT {elapsed} {quantize(s)} {poly}")


if __name__ == "__main__":
    main()
