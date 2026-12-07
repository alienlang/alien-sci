"""Emit Alien geodesy fixture definitions to stdout.

Reference environment: geographiclib==2.1, pyproj==3.7.2 (PROJ 9.5.1),
mpmath==1.3.0. These are test-data tools, not Alien dependencies.
"""

import math
import random

import mpmath as mp
from geographiclib.geodesic import Geodesic
from pyproj import Proj, Transformer


def emit(name, rows):
    print(f";; Independent binary64 reference fixtures; {len(rows)} cases.")
    print(f"(def- {name} () -> f64-vec\n  (f64-vec-from-list (list")
    for row in rows:
        print("    " + " ".join(repr(float(v)) for v in row))
    print("  )))\n")


def inverse_rows(rng):
    wgs = Geodesic.WGS84
    special = [
        (0, 0, 0, 0), (54, 20, 54, 20), (0, 0, 0, 179.999), (0, 0, 0, 180),
        (30, 0, -29.999, 179.999), (-30.12345, 0, 30.12344, 179.95),
        (40.6, -73.8, 49.01666667, 2.55), (80, 179.99, 80, -179.99),
        (90, 45, 60, -130), (-90, 120, 90, -80), (89.9999, 0, 88, -100),
        (0, 0, 0, 9e-9), (5, 15, 5.000000006, 15.000000007),
        (19, 20, 19.000000009, 20), (0, 20, 0, 21), (80, 0, -80, 0),
        (89.262080389218, 0, -89.262080389218, 179.99220798277538),
        (88.202499451857, 0, -88.202499451857, 179.98102203299286),
        (48.522876735459, 0, -48.52287673545898, 179.59972045622308),
        (23, 11, -23, -169), (23, 11, -23, -168.99),
    ]
    global_pairs = [(rng.uniform(-89, 89), rng.uniform(-180, 180),
                     rng.uniform(-89, 89), rng.uniform(-180, 180)) for _ in range(48)]
    for shape, cases in [(wgs, special + global_pairs),
                         (Geodesic(wgs.a, -1 / 150), [(10, 0, -10, 180), (60, 0, -61, 179.9),
                                                       (0, 0, 0, 180)] + global_pairs[:4]),
                         (Geodesic(wgs.a, 0), [(0, 0, 0, 180)] + global_pairs[4:9])]:
        for case in cases:
            v = shape.Inverse(*case, Geodesic.ALL)
            yields = [v[k] for k in ("s12", "azi1", "azi2", "m12", "M12", "M21", "S12")]
            yield [shape.f, *case, *yields]


def integration_rows():
    # Independently integrate the auxiliary-sphere geodesic ODE (Clairaut invariant)
    # and the ellipsoidal strip integral at 70 decimal digits, without order-six series.
    mp.mp.dps = 70
    for f, alpha0, sig1, sig2, lon0 in [(298.257223563, 30, -70, 44, -115), (298.257223563, -65, 20, 32, 130),
                                      (298.257223563, 20, 30, -40, 170), (298.257223563, 10, -65, 95, 90),
                                      (298.257223563, 75, 1, 171, 45), (298.257223563, 30, 5, 400, 42),
                                      (-150, 12, -64, 89, -172), (-150, -67, 85, -86, 170)]:
        a = mp.mpf(6378137)
        ff = 1 / mp.mpf(str(f))
        b = a * (1 - ff)
        e2 = ff * (2 - ff)
        ep2 = e2 / (1 - ff) ** 2
        ca = mp.cos(mp.radians(alpha0))
        sa = mp.sin(mp.radians(alpha0))
        start, stop = map(mp.radians, (sig1, sig2))

        def beta_sin(v):
            return ca * mp.sin(v)

        def lat(v):
            s = beta_sin(v)
            return mp.atan2(s, (1 - ff) * mp.sqrt(1 - s * s))

        def azi(v):
            return mp.atan2(sa, ca * mp.cos(v))

        def dn(v):
            return mp.sqrt(1 + ep2 * beta_sin(v) ** 2)

        def dlon(v):
            return ((1 - ff) * sa * dn(v)) / (1 - beta_sin(v) ** 2)

        # Subdivide at roughly 17 degrees for the polar peaks in d(longitude)/d(sigma).
        n = max(1, math.ceil(abs(sig2 - sig1) / 17))
        arc = [start + (stop - start) * i / n for i in range(n + 1)]
        quad = lambda fn: mp.quad(fn, arc, method="gauss-legendre")
        lon = (lon0 + mp.degrees(quad(dlon)) + 180) % 360 - 180
        yield [ff, mp.degrees(lat(start)), lon0, mp.degrees(azi(start)), b * quad(dn),
               mp.degrees(lat(stop)), lon, mp.degrees(azi(stop))]


def projection_rows(rng):
    specs = [
        (0, Proj("+proj=utm +ellps=WGS84 +zone=30"), [(0, -3), (80, 27), (32, -33), (0, 27)]),
        (1, Proj("+proj=utm +ellps=WGS84 +zone=60 +south"), [(-80, -153), (-10, 147), (0, 177), (-45, -180)]),
        (2, Proj("+proj=lcc +lon_0=-96 +lat_0=39 +lat_1=33 +lat_2=45 +ellps=WGS84"), [(42, -75), (23, -118)]),
        (3, Proj("+proj=aea +lon_0=-96 +lat_0=39 +lat_1=29.5 +lat_2=45.5 +ellps=WGS84"), [(42, -75), (23, -118)]),
        (4, Proj("EPSG:32661"), [(84, 1), (89, 90), (90, 0), (85, 179.99)]),
        (5, Proj("EPSG:32761"), [(-80, -180), (-88, 45), (-90, 0), (-85, -30)]),
        (6, Proj("EPSG:3857"), [(85.0511287798066, 180), (-85.0511287798066, -180), (0, 0), (45, -120)]),
        (7, Proj("+proj=lcc +lon_0=142 +lat_0=-35 +lat_1=-30 +lat_2=-47 +ellps=WGS84"), [(-42, 155), (-21, 121)]),
        (8, Proj("+proj=aea +lon_0=142 +lat_0=-35 +lat_1=-30 +lat_2=-47 +ellps=WGS84"), [(-42, 155), (-21, 121)]),
    ]
    specs[0][2].extend((rng.uniform(0, 80), rng.uniform(-33, 27)) for _ in range(14))
    specs[1][2].extend((rng.uniform(-80, 0), rng.uniform(147, 180)) for _ in range(14))
    for k, proj, cases in specs:
        for lat, lon in cases:
            x, y = proj(lon, lat)
            d = proj.get_factors(lon, lat) if k < 2 else None
            yield [k, lat, lon, x, y, d.meridian_convergence if d else 0, d.meridional_scale if d else 1]


def cartesian_rows(rng):
    project = Transformer.from_crs(4979, 4978, always_xy=True)
    cases = [(lat, lon, h) for (lat, lon) in [(0, 0), (90, 90), (-90, -180), (45, 179.99), (-82, 180),
                                           (26, -180), (89.9999, 90)] for h in [-6300000, 0, 36000000]]
    cases.extend((rng.uniform(-90, 90), rng.uniform(-180, 180), rng.uniform(-6300000, 36000000)) for _ in range(20))
    for lat, lon, h in cases:
        yield [lat, lon, h, *project.transform(lon, lat, h)]


def main():
    rng = random.Random(690481)
    print(";;; Generated fixtures, see tests/data/geodesy_reference.py for sources and reproduction.\n")
    emit("inverse-reference", list(inverse_rows(rng)))
    emit("integrated-reference", list(integration_rows()))
    emit("projection-reference", list(projection_rows(rng)))
    emit("cartesian-reference", list(cartesian_rows(rng)))


if __name__ == "__main__":
    main()
