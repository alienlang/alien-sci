// Matched scalar photovoltaic benchmark baseline. See README.md for the fixture
// contract.
#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

typedef struct {
  double x, y;
} Pair;
typedef struct {
  double il, i0, rs, g, a;
} Cell;

// Newton in the log domain; no exponentiation of large positive inputs.
static double omega(double y) {
  if ((y < (-38.0))) {
    return exp(y);
  }
  double w = ((y < 1.0) ? exp(y) : (y - log(y)));
  int j = 0;
  while (j <= 7) {
    double r = ((y - w) - log(w));
    double v = (w + (r * (w / (w + 1.0))));
    if (w == v) {
      return v;
    }
    w = v;
    j += 1;
  }
  return w;
}

// Inversion of x + exp(x+l) = b without subtracting large, nearly equal values.
static double elin(double b, double l) {
  double y = (b + l);
  double w = omega(y);
  return ((y > 1.0) ? (log(w) - l) : (b - w));
}

// Photocurrent less dark diode and shunt loss, and minus dI/dx.
static Pair junction(Cell p, double x) {
  double ga = (p.g * p.a);
  return (
      (Pair){((p.il - (p.i0 * expm1(x))) - (ga * x)), (ga + (p.i0 * exp(x)))});
}

// Lambert solution followed by one junction-residual correction.
static double direct(Cell p, double v) {
  double den = (p.a * (1.0 + (p.rs * p.g)));
  double l = ((log(p.rs) + log(p.i0)) - log(den));
  double b = ((v + (p.rs * (p.il + p.i0))) / den);
  double x = elin(b, l);
  Pair j = junction(p, x);
  return (x + (((v - (p.a * x)) + (p.rs * j.x)) / (p.a + (p.rs * j.y))));
}

// Select the less cancellation-prone equation for terminal current.
static double terminal(Cell p, double v, double x) {
  Pair j = junction(p, x);
  if (((p.rs * j.y) > p.a)) {
    return (((p.a * x) - v) / p.rs);
  }
  return j.x;
}

// Inverse voltage and analytic slope along the single-diode curve.
static Pair vslope(Cell p, double i) {
  double d = (p.il - i);
  double ga = (p.g * p.a);
  double x = elin(((d + p.i0) / ga), (log(p.i0) - log(ga)));
  double z = ((d - (p.i0 * expm1(x))) - (ga * x));
  x += (z / (ga + (p.i0 * exp(x))));
  double v = ((p.a * x) - (p.rs * i));
  return ((Pair){v, (((-p.a) / (ga + (p.i0 * exp(x)))) - p.rs)});
}

// Bisect terminal power stationarity in the junction coordinate.
static double sde_mpp(Cell p) {
  double oc = vslope(p, 0.0).x;
  double lo = direct(p, 0.0);
  double sc = terminal(p, 0.0, lo);
  double hi = (oc / p.a);
  int n = 90;
  double x = lo;
  while (n >= 0) {
    x = (lo + (0.5 * (hi - lo)));
    if (((n == 0) || (x == lo) || (x == hi))) {
      break;
    }
    Pair j = junction(p, x);
    double v = ((p.a * x) - (p.rs * j.x));
    double sign = (j.x - (v * (j.y / (p.a + (p.rs * j.y)))));
    if (sign > 0.0) {
      lo = x;
    } else {
      if (sign < 0.0) {
        hi = x;
      } else {
        break;
      }
    }
    n -= 1;
  }
  double i = junction(p, x).x;
  return ((((p.a * x) - (p.rs * i)) * i) + (oc + sc));
}

// Five terminal voltages and one MPP per operating point.
static double diode(int k) {
  double u = ((double)((k % 257)) / 256.0);
  double q = ((double)((k % 97)) / 96.0);
  Cell p = ((Cell){(4.3 + (4.6 * u)), 2e-09, (0.15 + (0.3 * q)), (1.0 / 250.0),
                   0.9});
  double total = sde_mpp(p);
  int j = 0;
  while (j < 5) {
    double v = (4.0 + (4.0 * (double)(j)));
    total += terminal(p, v, direct(p, v));
    j += 1;
  }
  return total;
}

// Spencer sun position, Kasten-Young absolute mass and Hay-Davies POA.
static double solar(int k) {
  double site = (double)((k / 8760));
  int j = (k % 8760);
  double x = (0.01721420632103996 * (double)((j / 24)));
  double hour = (double)((j % 24));
  double lat = ((-37.6) + (16.4 * site));
  double lon = ((-121.4) + (50.3 * site));
  double c = cos(x);
  double s = sin(x);
  double c2 = cos((2.0 * x));
  double s2 = sin((2.0 * x));
  double e =
      (229.1831180523293 *
       (7.5e-06 + ((0.001868 * c) + (((-0.032077) * s) +
                                     (((-0.014615) * c2) - (0.040849 * s2))))));
  double decl =
      (0.006918 +
       (((-0.399912) * c) +
        ((0.070257 * s) + (((-0.006758) * c2) +
                           ((0.000907 * s2) + (((-0.002697) * cos((3.0 * x))) +
                                               (0.00148 * sin((3.0 * x)))))))));
  double ha = (((15.0 * (hour - 12.0)) + lon) + (0.25 * e));
  if (ha > 180.0) {
    ha -= 360.0;
  } else {
    if ((ha < (-180.0))) {
      ha += 360.0;
    }
  }
  double rad = 0.017453292519943295;
  double deg = 57.29577951308232;
  double sl = sin((rad * lat));
  double cl = cos((rad * lat));
  double sd = sin(decl);
  double cd = cos(decl);
  double east = ((-sin((rad * ha))) * cd);
  double h = (cos((rad * ha)) * cd);
  double north = ((cl * sd) - (sl * h));
  double up = ((sl * sd) + (cl * h));
  double z = (deg * atan2(sqrt(((east * east) + (north * north))), up));
  double az = (deg * atan2(east, north));
  if (az < 0.0) {
    az += 360.0;
  }
  double out = (z + (0.1 * az));
  if (z >= 90.0) {
    return out;
  }
  double cz = cos((rad * z));
  double am = ((1.0 / (cz + (0.50572 * pow((96.07995 - z), (-1.6364))))) *
               (100000.0 / 101325.0));
  double extra =
      (1366.1 *
       (1.00011 + ((0.034221 * c) +
                   ((0.00128 * s) + ((0.000719 * c2) + (7.7e-05 * s2))))));
  double tilt = (rad * (18.0 + (4.0 * site)));
  double mu = ((cz * cos(tilt)) +
               ((sin((rad * z)) * sin(tilt)) * cos((rad * (az - 179.0)))));
  if (mu < 0.0) {
    mu = 0.0;
  }
  if (mu > 1.0) {
    mu = 1.0;
  }
  double ai = (740.0 / extra);
  double rb = (mu / ((cz > 0.0174524064372836) ? cz : 0.0174524064372836));
  double sky = (0.5 * (1.0 + cos(tilt)));
  double poa = (((740.0 * mu) + (140.0 * ((ai * rb) + ((1.0 - ai) * sky)))) +
                ((((740.0 * cz) + 140.0) * 0.22) * (1.0 - sky)));
  return (out + (am + poa));
}

// Evaluate both active groups, including one-sided tangents at activation.
static Pair curve(Cell p, Cell q, double kp, double kq, double i, bool right) {
  double vb = (-0.5);
  double db = 0.0;
  double vd = (-0.5);
  double dd = 0.0;
  if (((i < kp) || ((i == kp) && (!right)))) {
    Pair b = vslope(p, i);
    vb = b.x;
    db = b.y;
  }
  if (((i < kq) || ((i == kq) && (!right)))) {
    Pair d = vslope(q, i);
    vd = d.x;
    dd = d.y;
  }
  return ((Pair){((vb + vb) + vd), ((db + db) + dd)});
}

// Bracketed Newton for the short-circuit current under bypass clamping.
static double string_sc(Cell p, Cell q, double kp, double kq, double hi0) {
  double lo = 0.0;
  double hi = hi0;
  double x = (0.5 * hi);
  int n = 100;
  while (((n > 0) && (x != lo) && (x != hi))) {
    Pair z = curve(p, q, kp, kq, x, false);
    double v = z.x;
    double d = z.y;
    if (((v == 0.0) && (d < 0.0))) {
      return x;
    }
    if (v > 0.0) {
      lo = x;
    } else {
      hi = x;
    }
    double nx = ((d != 0.0) ? (x - (v / d)) : lo);
    x = (((nx > lo) && (nx < hi) && (fabs((nx - x)) < (0.75 * (hi - lo))))
             ? nx
             : (lo + (0.5 * (hi - lo))));
    n -= 1;
  }
  return hi;
}

// Power stationarity on the selected string active set.
static double d_power(Cell p, Cell q, double kp, double kq, double i,
                      bool right) {
  Pair j = curve(p, q, kp, kq, i, right);
  return (j.x + (i * j.y));
}

// Identify and bisect the unique local peak on an active set.
static double peak(Cell p, Cell q, double kp, double kq, double low,
                   double high) {
  if (((d_power(p, q, kp, kq, low, true) <= 0.0) ||
       (d_power(p, q, kp, kq, high, false) >= 0.0))) {
    return 0.0;
  }
  double x = low;
  double lo = low;
  double hi = high;
  int n = 82;
  while (n >= 0) {
    x = (lo + (0.5 * (hi - lo)));
    if (((n == 0) || (x == lo) || (x == hi))) {
      break;
    }
    if ((d_power(p, q, kp, kq, x, false) > 0.0)) {
      lo = x;
    } else {
      hi = x;
    }
    n -= 1;
  }
  return (x * curve(p, q, kp, kq, x, false).x);
}

// Geometric Planck tail and its derivative for the fixture domain (z >= 0.5).
static Pair photons(double x, double z) {
  double e = exp((-z));
  double t = e;
  double s = 0.0;
  double ds = 0.0;
  int j = 1;
  while (j <= 88) {
    double n = (1.0 / (double)(j));
    double d = (t * ((x * x) + ((2.0 * n) * (x + n))));
    double u = (s + (d * n));
    double du = (ds + d);
    if (((u == s) && (du == ds))) {
      return ((Pair){u, du});
    }
    s = u;
    ds = du;
    t *= e;
    j += 1;
  }
  return ((Pair){s, ds});
}

// Generalized Bose-Einstein detailed balance at 6000 K and 300 K.
static double sq(double eg) {
  double kc = (8.617333262145179e-05 * 300.0);
  double area = (2.16e-05 * (20.0 * (20.0 * 20.0)));
  double x = (eg / kc);
  double xs = (x / 20.0);
  double sun = photons(xs, xs).x;
  double dark = photons(x, x).x;
  double light = (2.16e-05 * ((8000.0 * sun) - dark));
  double lo = 0.0;
  double hi = x;
  int n = 64;
  while (n > 0) {
    double v = (lo + (0.5 * (hi - lo)));
    if (((v == lo) || (v == hi))) {
      break;
    }
    Pair p = photons(x, (x - v));
    if (((light - (p.x - dark)) > (v * p.y))) {
      lo = v;
    } else {
      hi = v;
    }
    n -= 1;
  }
  double emit = photons(x, (x - lo)).x;
  return (
      ((lo * (light - (emit - dark))) / ((area * 20.0) * 6.493939402266829)) +
      (lo * kc));
}

// Three 20-cell groups; the bright bypass knees are above short circuit.
static double shade(int k) {
  double u = ((double)((k % 251)) / 250.0);
  double il = (7.0 + (1.2 * u));
  double g = (0.32 + (0.12 * u));
  Cell p = ((Cell){il, 2e-09, 0.12, (1.0 / 300.0), 0.8});
  Cell q = ((Cell){(il * g), 2e-09, 0.12, (1.0 / (300.0 / g)), 0.8});
  double kp = terminal(p, (-0.5), direct(p, (-0.5)));
  double kq = terminal(q, (-0.5), direct(q, (-0.5)));
  double ip = terminal(p, 0.0, direct(p, 0.0));
  double iq = terminal(q, 0.0, direct(q, 0.0));
  double oc = ((vslope(p, 0.0).x + vslope(p, 0.0).x) + vslope(q, 0.0).x);
  double hi = string_sc(p, q, kp, kq, ((ip > iq) ? ip : iq));
  if (oc == 0.0) {
    hi = 0.0;
  }
  double a = peak(p, q, kp, kq, 0.0, kq);
  double b = peak(p, q, kp, kq, kq, hi);
  return (((a > b) ? a : b) + (100.0 * sq((0.5 + (1.5 * u)))));
}

typedef double (*Kernel)(int);
static int64_t work(Kernel f, int n) {
  double s = 0.0;
  for (int i = 0; i < n; ++i)
    s += f(i);
  return (int64_t)(0.5 + s * 1000.0);
}

static int64_t nanos(void) {
  struct timespec ts;
  if (clock_gettime(CLOCK_MONOTONIC, &ts))
    return 0;
  return (int64_t)ts.tv_sec * 1000000000 + (int64_t)ts.tv_nsec;
}

int main(int argc, char **argv) {
  if (argc != 2)
    return 2;
  int n;
  Kernel k;
  if (!strcmp(argv[1], "solar")) {
    k = solar;
    n = 52560;
  } else if (!strcmp(argv[1], "diode")) {
    k = diode;
    n = 20000;
  } else if (!strcmp(argv[1], "shade-sq")) {
    k = shade;
    n = 500;
  } else
    return 2;
  int64_t w = work(k, n), start = nanos();
  int64_t hash = work(k, n), ns = nanos() - start;
  if (hash != w || ns <= 0)
    return 1;
  printf("%s %lld %lld\n", argv[1], (long long)ns, (long long)hash);
  return 0;
}
