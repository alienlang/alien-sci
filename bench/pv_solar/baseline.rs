// Matched scalar photovoltaic benchmark baseline. See README.md for the fixture contract.
use std::time::Instant;

#[derive(Clone, Copy)]
struct Pair { x: f64, y: f64 }
#[derive(Clone, Copy)]
struct Cell { il: f64, i0: f64, rs: f64, g: f64, a: f64 }

// Newton in the log domain; no exponentiation of large positive inputs.
fn omega(y: f64) -> f64 {
    if y < (-38.0) {
        return (y).exp();
    }
    let mut w: f64 = if y < 1.0 { (y).exp() } else { y - (y).ln() };
    let mut j: i32 = 0;
    while j <= 7 {
        let r: f64 = (y - w) - (w).ln();
        let v: f64 = w + (r * (w / (w + 1.0)));
        if w == v {
            return v;
        }
        w = v;
        j += 1;
    }
    return w;
}

// Inversion of x + exp(x+l) = b without subtracting large, nearly equal values.
fn elin(b: f64, l: f64) -> f64 {
    let y: f64 = b + l;
    let w: f64 = omega(y);
    return if y > 1.0 { (w).ln() - l } else { b - w };
}

// Photocurrent less dark diode and shunt loss, and minus dI/dx.
fn junction(p: Cell, x: f64) -> Pair {
    let ga: f64 = p.g * p.a;
    return Pair { x: ((p.il - (p.i0 * (x).exp_m1())) - (ga * x)), y: (ga + (p.i0 * (x).exp())) };
}

// Lambert solution followed by one junction-residual correction.
fn direct(p: Cell, v: f64) -> f64 {
    let den: f64 = p.a * (1.0 + (p.rs * p.g));
    let l: f64 = ((p.rs).ln() + (p.i0).ln()) - (den).ln();
    let b: f64 = (v + (p.rs * (p.il + p.i0))) / den;
    let x: f64 = elin(b, l);
    let j: Pair = junction(p, x);
    return x + (((v - (p.a * x)) + (p.rs * j.x)) / (p.a + (p.rs * j.y)));
}

// Select the less cancellation-prone equation for terminal current.
fn terminal(p: Cell, v: f64, x: f64) -> f64 {
    let j: Pair = junction(p, x);
    if (p.rs * j.y) > p.a {
        return ((p.a * x) - v) / p.rs;
    }
    return j.x;
}

// Inverse voltage and analytic slope along the single-diode curve.
fn vslope(p: Cell, i: f64) -> Pair {
    let d: f64 = p.il - i;
    let ga: f64 = p.g * p.a;
    let mut x: f64 = elin((d + p.i0) / ga, (p.i0).ln() - (ga).ln());
    let z: f64 = (d - (p.i0 * (x).exp_m1())) - (ga * x);
    x += z / (ga + (p.i0 * (x).exp()));
    let v: f64 = (p.a * x) - (p.rs * i);
    return Pair { x: v, y: (((-p.a) / (ga + (p.i0 * (x).exp()))) - p.rs) };
}

// Bisect terminal power stationarity in the junction coordinate.
fn sde_mpp(p: Cell) -> f64 {
    let oc: f64 = vslope(p, 0.0).x;
    let mut lo: f64 = direct(p, 0.0);
    let sc: f64 = terminal(p, 0.0, lo);
    let mut hi: f64 = oc / p.a;
    let mut n: i32 = 90;
    let mut x: f64 = lo;
    while n >= 0 {
        x = lo + (0.5 * (hi - lo));
        if (n == 0) || (x == lo) || (x == hi) {
            break;
        }
        let j: Pair = junction(p, x);
        let v: f64 = (p.a * x) - (p.rs * j.x);
        let sign: f64 = j.x - (v * (j.y / (p.a + (p.rs * j.y))));
        if sign > 0.0 {
            lo = x;
        } else {
            if sign < 0.0 {
                hi = x;
            } else {
                break;
            }
        }
        n -= 1;
    }
    let i: f64 = junction(p, x).x;
    return (((p.a * x) - (p.rs * i)) * i) + (oc + sc);
}

// Five terminal voltages and one MPP per operating point.
fn diode(k: i32) -> f64 {
    let u: f64 = ((k % 257) as f64) / 256.0;
    let q: f64 = ((k % 97) as f64) / 96.0;
    let p: Cell = Cell { il: (4.3 + (4.6 * u)), i0: 2e-09, rs: (0.15 + (0.3 * q)), g: (1.0 / 250.0), a: 0.9 };
    let mut total: f64 = sde_mpp(p);
    let mut j: i32 = 0;
    while j < 5 {
        let v: f64 = 4.0 + (4.0 * (j as f64));
        total += terminal(p, v, direct(p, v));
        j += 1;
    }
    return total;
}

// Spencer sun position, Kasten-Young absolute mass and Hay-Davies POA.
fn solar(k: i32) -> f64 {
    let site: f64 = (k / 8760) as f64;
    let j: i32 = k % 8760;
    let x: f64 = 0.01721420632103996 * ((j / 24) as f64);
    let hour: f64 = (j % 24) as f64;
    let lat: f64 = (-37.6) + (16.4 * site);
    let lon: f64 = (-121.4) + (50.3 * site);
    let c: f64 = (x).cos();
    let s: f64 = (x).sin();
    let c2: f64 = ((2.0 * x)).cos();
    let s2: f64 = ((2.0 * x)).sin();
    let e: f64 = 229.1831180523293 * (7.5e-06 + ((0.001868 * c) + (((-0.032077) * s) + (((-0.014615) * c2) - (0.040849 * s2)))));
    let decl: f64 = 0.006918 + (((-0.399912) * c) + ((0.070257 * s) + (((-0.006758) * c2) + ((0.000907 * s2) + (((-0.002697) * ((3.0 * x)).cos()) + (0.00148 * ((3.0 * x)).sin()))))));
    let mut ha: f64 = ((15.0 * (hour - 12.0)) + lon) + (0.25 * e);
    if ha > 180.0 {
        ha -= 360.0;
    } else {
        if ha < (-180.0) {
            ha += 360.0;
        }
    }
    let rad: f64 = 0.017453292519943295;
    let deg: f64 = 57.29577951308232;
    let sl: f64 = ((rad * lat)).sin();
    let cl: f64 = ((rad * lat)).cos();
    let sd: f64 = (decl).sin();
    let cd: f64 = (decl).cos();
    let east: f64 = (-((rad * ha)).sin()) * cd;
    let h: f64 = ((rad * ha)).cos() * cd;
    let north: f64 = (cl * sd) - (sl * h);
    let up: f64 = (sl * sd) + (cl * h);
    let z: f64 = deg * ((((east * east) + (north * north))).sqrt()).atan2(up);
    let mut az: f64 = deg * (east).atan2(north);
    if az < 0.0 {
        az += 360.0;
    }
    let out: f64 = z + (0.1 * az);
    if z >= 90.0 {
        return out;
    }
    let cz: f64 = ((rad * z)).cos();
    let am: f64 = (1.0 / (cz + (0.50572 * ((96.07995 - z)).powf(-1.6364)))) * (100000.0 / 101325.0);
    let extra: f64 = 1366.1 * (1.00011 + ((0.034221 * c) + ((0.00128 * s) + ((0.000719 * c2) + (7.7e-05 * s2)))));
    let tilt: f64 = rad * (18.0 + (4.0 * site));
    let mut mu: f64 = (cz * (tilt).cos()) + ((((rad * z)).sin() * (tilt).sin()) * ((rad * (az - 179.0))).cos());
    if mu < 0.0 {
        mu = 0.0;
    }
    if mu > 1.0 {
        mu = 1.0;
    }
    let ai: f64 = 740.0 / extra;
    let rb: f64 = mu / if cz > 0.0174524064372836 { cz } else { 0.0174524064372836 };
    let sky: f64 = 0.5 * (1.0 + (tilt).cos());
    let poa: f64 = ((740.0 * mu) + (140.0 * ((ai * rb) + ((1.0 - ai) * sky)))) + ((((740.0 * cz) + 140.0) * 0.22) * (1.0 - sky));
    return out + (am + poa);
}

// Evaluate both active groups, including one-sided tangents at activation.
fn curve(p: Cell, q: Cell, kp: f64, kq: f64, i: f64, right: bool) -> Pair {
    let mut vb: f64 = -0.5;
    let mut db: f64 = 0.0;
    let mut vd: f64 = -0.5;
    let mut dd: f64 = 0.0;
    if (i < kp) || ((i == kp) && (!right)) {
        let b: Pair = vslope(p, i);
        vb = b.x;
        db = b.y;
    }
    if (i < kq) || ((i == kq) && (!right)) {
        let d: Pair = vslope(q, i);
        vd = d.x;
        dd = d.y;
    }
    return Pair { x: ((vb + vb) + vd), y: ((db + db) + dd) };
}

// Bracketed Newton for the short-circuit current under bypass clamping.
fn string_sc(p: Cell, q: Cell, kp: f64, kq: f64, hi0: f64) -> f64 {
    let mut lo: f64 = 0.0;
    let mut hi: f64 = hi0;
    let mut x: f64 = 0.5 * hi;
    let mut n: i32 = 100;
    while (n > 0) && (x != lo) && (x != hi) {
        let z: Pair = curve(p, q, kp, kq, x, false);
        let v: f64 = z.x;
        let d: f64 = z.y;
        if (v == 0.0) && (d < 0.0) {
            return x;
        }
        if v > 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let nx: f64 = if d != 0.0 { x - (v / d) } else { lo };
        x = if (nx > lo) && (nx < hi) && (((nx - x)).abs() < (0.75 * (hi - lo))) { nx } else { lo + (0.5 * (hi - lo)) };
        n -= 1;
    }
    return hi;
}

// Power stationarity on the selected string active set.
fn d_power(p: Cell, q: Cell, kp: f64, kq: f64, i: f64, right: bool) -> f64 {
    let j: Pair = curve(p, q, kp, kq, i, right);
    return j.x + (i * j.y);
}

// Identify and bisect the unique local peak on an active set.
fn peak(p: Cell, q: Cell, kp: f64, kq: f64, low: f64, high: f64) -> f64 {
    if (d_power(p, q, kp, kq, low, true) <= 0.0) || (d_power(p, q, kp, kq, high, false) >= 0.0) {
        return 0.0;
    }
    let mut x: f64 = low;
    let mut lo: f64 = low;
    let mut hi: f64 = high;
    let mut n: i32 = 82;
    while n >= 0 {
        x = lo + (0.5 * (hi - lo));
        if (n == 0) || (x == lo) || (x == hi) {
            break;
        }
        if d_power(p, q, kp, kq, x, false) > 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        n -= 1;
    }
    return x * curve(p, q, kp, kq, x, false).x;
}

// Geometric Planck tail and its derivative for the fixture domain (z >= 0.5).
fn photons(x: f64, z: f64) -> Pair {
    let e: f64 = ((-z)).exp();
    let mut t: f64 = e;
    let mut s: f64 = 0.0;
    let mut ds: f64 = 0.0;
    let mut j: i32 = 1;
    while j <= 88 {
        let n: f64 = 1.0 / (j as f64);
        let d: f64 = t * ((x * x) + ((2.0 * n) * (x + n)));
        let u: f64 = s + (d * n);
        let du: f64 = ds + d;
        if (u == s) && (du == ds) {
            return Pair { x: u, y: du };
        }
        s = u;
        ds = du;
        t *= e;
        j += 1;
    }
    return Pair { x: s, y: ds };
}

// Generalized Bose-Einstein detailed balance at 6000 K and 300 K.
fn sq(eg: f64) -> f64 {
    let kc: f64 = 8.617333262145179e-05 * 300.0;
    let area: f64 = 2.16e-05 * (20.0 * (20.0 * 20.0));
    let x: f64 = eg / kc;
    let xs: f64 = x / 20.0;
    let sun: f64 = photons(xs, xs).x;
    let dark: f64 = photons(x, x).x;
    let light: f64 = 2.16e-05 * ((8000.0 * sun) - dark);
    let mut lo: f64 = 0.0;
    let mut hi: f64 = x;
    let mut n: i32 = 64;
    while n > 0 {
        let v: f64 = lo + (0.5 * (hi - lo));
        if (v == lo) || (v == hi) {
            break;
        }
        let p: Pair = photons(x, x - v);
        if (light - (p.x - dark)) > (v * p.y) {
            lo = v;
        } else {
            hi = v;
        }
        n -= 1;
    }
    let emit: f64 = photons(x, x - lo).x;
    return ((lo * (light - (emit - dark))) / ((area * 20.0) * 6.493939402266829)) + (lo * kc);
}

// Three 20-cell groups; the bright bypass knees are above short circuit.
fn shade(k: i32) -> f64 {
    let u: f64 = ((k % 251) as f64) / 250.0;
    let il: f64 = 7.0 + (1.2 * u);
    let g: f64 = 0.32 + (0.12 * u);
    let p: Cell = Cell { il: il, i0: 2e-09, rs: 0.12, g: (1.0 / 300.0), a: 0.8 };
    let q: Cell = Cell { il: (il * g), i0: 2e-09, rs: 0.12, g: (1.0 / (300.0 / g)), a: 0.8 };
    let kp: f64 = terminal(p, -0.5, direct(p, -0.5));
    let kq: f64 = terminal(q, -0.5, direct(q, -0.5));
    let ip: f64 = terminal(p, 0.0, direct(p, 0.0));
    let iq: f64 = terminal(q, 0.0, direct(q, 0.0));
    let oc: f64 = (vslope(p, 0.0).x + vslope(p, 0.0).x) + vslope(q, 0.0).x;
    let mut hi: f64 = string_sc(p, q, kp, kq, if ip > iq { ip } else { iq });
    if oc == 0.0 {
        hi = 0.0;
    }
    let a: f64 = peak(p, q, kp, kq, 0.0, kq);
    let b: f64 = peak(p, q, kp, kq, kq, hi);
    return (if a > b { a } else { b } + (100.0 * sq(0.5 + (1.5 * u))));
}

fn work(f: fn(i32) -> f64, n: i32) -> u64 {
    let mut sum = 0.0;
    for i in 0..n { sum += f(i); }
    (0.5 + sum * 1000.0) as u64
}

fn main() {
    let job = std::env::args().nth(1).expect("workload argument");
    let (k, n): (fn(i32) -> f64, i32) = match job.as_str() {
        "solar" => (solar, 52560), "diode" => (diode, 20000), "shade-sq" => (shade, 500),
        _ => panic!("unknown workload"),
    };
    let w = work(k, n);
    let start = Instant::now();
    let hash = work(k, n);
    let ns = start.elapsed().as_nanos();
    assert_eq!(hash, w);
    println!("{} {} {}", job, ns, hash);
}
