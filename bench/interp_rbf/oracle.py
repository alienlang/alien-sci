"""Generate the pure Alien oracle fixture functions with SciPy and NumPy.

Prints Alien source; no runtime dependency is added to the numerical modules.
"""

import numpy as np
from scipy import interpolate
from scipy.spatial.distance import cdist


def vector(values):
    """Render a contiguous binary64 vector as a round-trippable source literal."""
    values = [repr(float(x)) for x in np.asarray(values).ravel()]
    return "(f64-vec-from-list '(\n      " + "\n      ".join(
        " ".join(values[i:i + 6]) for i in range(0, len(values), 6)
    ) + "))"


def fixture(name, values):
    """Emit a named fixture, not an implementation-dependent digest."""
    print(f";; Independent reference fixture for {name}.\n(def- {name} () -> f64-vec\n  {vector(values)})\n")


def splines():
    """Reference derivatives and integrals on nonuniform knots."""
    x = np.array([-1.5, -0.8, -0.125, 0.375, 1.2, 2.1, 3.0])
    y = np.array([0.5, 1.1, -0.7, -0.25, 0.6, 1.5, 0.5])
    q = np.array([-1.5, -1.0625, -0.8, -0.3, 0.0, 0.38, 0.97, 1.55, 2.77, 3.0])
    fixture("spline-x", x)
    fixture("spline-y", y)
    fixture("spline-q", q)
    fits = {
        **{bc: interpolate.CubicSpline(x, y, bc_type=bc)
           for bc in ("not-a-knot", "natural", "clamped", "periodic")},
        "pchip": interpolate.PchipInterpolator(x, y),
        **{m: interpolate.Akima1DInterpolator(x, y, method=m) for m in ("akima", "makima")},
    }
    for name, fit in fits.items():
        a, b = (-5.9, 7.875) if name == "periodic" else (-1.1875, 2.775)
        fixture("ref-" + name, np.r_[*(fit(q, nu=i) for i in range(3)),
                                     fit.integrate(a, b), fit.integrate(x[0], b),
                                     fit(a, extrapolate="periodic") if name == "periodic" else 0.0])


def grids():
    """Reference bicubic values and exact partials from FITPACK."""
    x = np.array([-1.625, -0.5, 0.25, 0.75, 1.875])
    y = np.array([-1.5, -0.375, 0.125, 0.625, 1.125, 2.0])
    q = np.array([[-1.625, 2.0], [-1.0, -1.125], [-0.5, 0.125], [0.0, 0.875],
                  [0.625, -0.5], [1.125, 1.0], [1.875, -1.5]])
    xx, yy = np.meshgrid(x, y, indexing="ij")
    z = np.sin(xx + yy / 2) + np.cos(yy * xx) / 4
    fit = interpolate.RectBivariateSpline(x, y, z)
    fixture("grid-x", x)
    fixture("grid-y", y)
    fixture("grid-z", z)
    fixture("grid-q", q)
    fixture("ref-bicubic", np.stack([fit.ev(*q.T, dx=i, dy=j)
                                    for i, j in ((0, 0), (1, 0), (0, 1), (1, 1))], axis=-1))


def radial():
    """SciPy references, with independent dense solves for unsupported kernels."""
    rng = np.random.default_rng(21587)
    cases = [(2, "thin-plate-spline", 1.0, 0.0, 1), (3, "cubic", 1.0, 0.0, 1),
             (4, "quintic", 1.0, 0.025, 2), (2, "multiquadric", 1.4, 0.02, 0),
             (3, "gaussian", 1.25, 0.0, -1), (4, "wendland-c2", 0.55, 0.02, 1),
             (5, "inverse-multiquadric", 1.4, 0.03, 1), (2, "ph4", 1.0, 0.01, 2)]
    for dim in range(2, 6):
        x = rng.integers(-90, 90, (22, dim)) / 64
        q = rng.integers(-95, 95, (7, dim)) / 64
        y = np.sin(x.sum(axis=1)) + np.prod(x, axis=1) * 0.25
        fixture(f"cloud-{dim}", x)
        fixture(f"query-{dim}", q)
        fixture(f"data-{dim}", y)
        for d, name, eps, smoothing, degree in cases:
            if dim != d:
                continue
            if name in ("wendland-c2", "ph4"):
                if name == "wendland-c2":
                    kernel = lambda a: np.maximum(1 - a, 0) ** 4 * (1 + 4 * a)
                    powers = lambda a: np.column_stack([np.ones(len(a)), a])
                else:
                    kernel = lambda a: -(a ** 4) * np.log(np.where(a == 0, 1, a))
                    powers = lambda a: np.column_stack([np.ones(len(a)), a, a[:, 0] ** 2,
                                                        np.prod(a, axis=1), a[:, 1] ** 2])
                p = powers(x)
                k = kernel(eps * cdist(x, x)) + smoothing * np.eye(len(x))
                a = np.block([[k, p], [p.T, np.zeros((p.shape[1], p.shape[1]))]])
                coefs = np.linalg.solve(a, np.r_[y, np.zeros(p.shape[1])])
                v = np.c_[kernel(eps * cdist(q, x)), powers(q)] @ coefs
            else:
                fit = interpolate.RBFInterpolator(x, y, kernel=name.replace("-", "_"), epsilon=eps,
                                                    smoothing=smoothing, degree=degree)
                v = fit(q)
            fixture("ref-" + name, v)


if __name__ == "__main__":
    splines()
    grids()
    radial()
