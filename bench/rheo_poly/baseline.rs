#![allow(unused_mut, unused_parens)]
use std::time::Instant;

#[derive(Clone, Copy)]
struct State { x:f64, y:f64, z:f64, s:f64 }
#[derive(Clone, Copy)]
struct Pair { a:f64, b:f64 }

fn langevin(z: f64) -> f64 {
    if z < 0.6 {
        let mut q: f64 = z * z;
        let mut u: f64 = -2.3411706819824882e-12 + q * 2.3721017400233653e-13;
        let mut v: f64 = -2.2805151204592183e-10 + q * (2.3106432599002624e-11 + q * u);
        let mut a: f64 = -2.2214608789979678e-8 + q * (2.2507846516808994e-9 + q * v);
        let mut b: f64 = -0.0000021644042808063972 + q * (0.00000021925947851873778 + q * a);
        let mut c: f64 = -0.00021164021164021165 + q * (0.000021377799155576934 + q * b);
        let mut d: f64 = -0.022222222222222223 + q * (0.0021164021164021165 + q * c);
        return z * (0.33333333333333333 + q * d);
    }
    if z < 2.0 {
        let mut q: f64 = z * z;
        let mut den: f64 = 25.0;
        for i in 0..11 {
            den = ((23 - 2 * i) as f64) + q / den;
        }
        return z / den;
    }
    if z >= 22.0 {
        return 1.0 - 1.0 / z;
    }
    let mut x: f64 = -2.0 * z;
    let mut e: f64 = (x).exp();
    return (1.0 - 1.0 / z) + 2.0 * e / (-(x).exp_m1());
}

fn inverse(r: f64) -> f64 {
    let mut gap: f64 = 1.0 - r;
    let mut lo: f64 = 3.0 * r;
    if r < 1e-8 {
        return lo;
    }
    if r >= 0.9545454545454546 {
        return 1.0 / gap;
    }
    let mut hi: f64 = lo / gap;
    let mut z: f64 = r * (3.0 - r * r) / (gap * (1.0 + r));
    for i in 0..=80 {
        let mut err: f64 = langevin(z) - r;
        if (err == 0.0 || i == 80) {
            return z;
        }
        if err < 0.0 {
            lo = z;
        } else {
            hi = z;
        }
        let mut q: f64 = z * z;
        let mut d: f64;
        if z < 0.6 {
            d = 0.33333333333333333 + q * (-0.06666666666666667 + q * 0.010582010582010582);
        } else {
            let mut e: f64 = (-2.0 * z).exp();
            let mut v: f64 = 1.0 - e;
            d = 1.0 / q - 4.0 * e / (v * v);
        }
        let mut p: f64 = z - err / d;
        let mut n: f64 = (if (p > lo && p < hi) { p } else { lo + 0.5 * (hi - lo) });
        if ((p == z || n == lo) || n == hi) {
            return z;
        }
        z = n;
    }
    panic!("rheology baseline rejected fixture");
}

fn saos(w: f64, tube: i32) -> Pair {
    let mut g: f64 = 0.0;
    let mut l: f64 = 0.0;
    for p in ((0+1)..=128).rev() {
        let mut j: f64 = ((if tube != 0 { 2 * p - 1 } else { p }) as f64);
        let mut q: f64 = j * j;
        let mut tau: f64 = (if tube != 0 { 1.4 / q } else { 1.1 / (9.869604401089358 * q) });
        let mut weight: f64 = (if tube != 0 { (0.8105694691387022 * 2.3) / q } else { 1.5 });
        let mut x: f64 = w * tau;
        let mut z: f64 = (if x <= 1.0 { x } else { 1.0 / x });
        let mut den: f64 = 1.0 + z * z;
        g += weight * (((if x <= 1.0 { z * z } else { 1.0 })) / den);
        l += weight * (z / den);
    }
    return Pair { a: g, b: l };
}

fn chains(count: i32) -> f64 {
    let mut sum: f64 = 0.0;
    for i in 0..count {
        let mut w: f64 = 0.05 + 0.00390625 * (((i * 37) & 1023) as f64);
        let mut r: f64 = 0.01 + 0.000953125 * (((i * 11) & 1023) as f64);
        let mut a: Pair = saos(w, 0);
        let mut b: Pair = saos(w, 1);
        sum += ((inverse(r) + a.a) + 3.0 * a.b) + (5.0 * b.a + 7.0 * b.b);
    }
    return sum;
}

fn law(q: f64) -> Pair {
    let mut y: f64 = 0.9 * q;
    let mut d: f64 = 1.0 + y * y;
    let mut e: f64 = (8.0 - 0.7) / ((d).sqrt()).sqrt();
    return Pair { a: q * (0.7 + e), b: 0.7 + e * (0.5 + 0.5 / d) };
}

fn gamma_wall(target: f64) -> f64 {
    let mut q: f64 = target / 8.0;
    let mut lo: f64 = 0.0;
    let mut hi: f64 = 0.0;
    for _ in 0..96 {
        let mut v: Pair = law(q);
        let mut e: f64 = v.a - target;
        if (e).abs() <= 2e-15 * target {
            return q;
        }
        if e < 0.0 {
            lo = q;
        } else {
            hi = q;
        }
        let mut p: f64 = q - e / v.b;
        q = (if (p > lo && ((hi == 0.0 || p < hi))) { p } else { ((if hi == 0.0 { lo * 4.0 } else { lo + 0.5 * (hi - lo) })) });
    }
    panic!("rheology baseline rejected fixture");
}

fn integrand(s: f64, w: f64, tau: f64) -> f64 {
    let mut v: Pair = law(s * w);
    let mut u: f64 = v.a / tau;
    return (s * (u * u)) * (v.b * (w / tau));
}

fn node(w: f64, tau: f64, mid: f64, half: f64, x: f64, weight: f64) -> f64 {
    let mut d: f64 = half * x;
    return weight * (integrand(mid - d, w, tau) + integrand(mid + d, w, tau));
}

fn gauss(w: f64, tau: f64, a: f64, b: f64) -> f64 {
    let mut h: f64 = 0.5 * (b - a);
    let mut m: f64 = a + h;
    let mut p: f64 = node(w, tau, m, h, 0.1834346424956498, 0.3626837833783620);
    let mut q: f64 = node(w, tau, m, h, 0.5255324099163290, 0.3137066458778873);
    let mut s: f64 = node(w, tau, m, h, 0.7966664774136267, 0.2223810344533745);
    let mut u: f64 = node(w, tau, m, h, 0.9602898564975363, 0.1012285362903763);
    return h * ((p + q) + (s + u));
}

fn quad(w: f64, tau: f64, a: f64, b: f64, old: f64, tol: f64, depth: i32) -> f64 {
    let mut mid: f64 = 0.5 * (a + b);
    let mut u: f64 = gauss(w, tau, a, mid);
    let mut v: f64 = gauss(w, tau, mid, b);
    let mut sum: f64 = u + v;
    if (sum - old).abs() <= tol {
        return sum;
    }
    if depth == 0 {
        panic!("rheology baseline rejected fixture");
    }
    return quad(w, tau, a, mid, u, 0.5 * tol, depth - 1) + quad(w, tau, mid, b, v, 0.5 * tol, depth - 1);
}

fn cy_integral(w: f64, tw: f64) -> f64 {
    let mut knee: f64 = (1.0 / 0.9) / w;
    let mut rel: f64 = 1.5e-14;
    let mut g: f64 = gauss(w, tw, 0.0, 1.0);
    if !(((knee > 0.0 && knee < 0.015625))) {
        return quad(w, tw, 0.0, 1.0, g, rel * g, 16);
    }
    let mut a: f64 = 0.0;
    let mut sum: f64 = 0.0;
    let mut floor: f64 = (rel * 0.0009765625) * g;
    for _ in 0..384 {
        if a >= 1.0 {
            return sum;
        }
        let mut next: f64 = (if a < knee { knee } else { 8.0 * a });
        let mut b: f64 = (if next < 1.0 { next } else { 1.0 });
        let mut q: f64 = gauss(w, tw, a, b);
        let mut tol: f64 = rel * q;
        sum += quad(w, tw, a, b, q, (if tol > floor { tol } else { floor }), 16);
        a = b;
    }
    panic!("rheology baseline rejected fixture");
}

fn flux(tw: f64, hb: i32) -> Pair {
    if hb != 0 {
        if tw <= 0.7 {
            return Pair { a: 0.0, b: 0.0 };
        }
        let mut x: f64 = (tw - 0.7) / 1.1;
        let mut w: f64 = x * x;
        let mut a: f64 = 0.7 / tw;
        let mut d: f64 = (tw - 0.7) / tw;
        let mut v: f64 = d * ((a * a / 3.0 + (2.0 * a) * (d / 4.0)) + d * d / 5.0);
        return Pair { a: w, b: w * v };
    }
    let mut w: f64 = gamma_wall(tw);
    return Pair { a: w, b: w * cy_integral(w, tw) };
}

fn pressure(goal: f64, hb: i32) -> f64 {
    let mut y: f64 = (if hb != 0 { 0.7 } else { 0.0 });
    let mut w: f64 = goal * 4.0;
    let mut x: f64 = (if hb != 0 { 1.1 * (w).sqrt() } else { 8.0 * w });
    let mut lo: f64 = 0.0;
    let mut hi: f64 = 0.0;
    if hb != 0 {
        let mut first: f64 = 0.7000000000000001;
        if flux(first, hb).b >= goal {
            return first;
        }
        lo = first - y;
        if x < lo {
            x = lo;
        }
    }
    if (!(hb != 0) && ((!((x).is_finite()) || x <= 0.0))) {
        let mut alt: f64 = (0.7 * goal) * 4.0;
        x = (if ((alt).is_finite() && alt > 0.0) { alt } else { 1.1235582092889473e307 });
    }
    for _ in 0..96 {
        let mut tw: f64 = x + y;
        let mut v: Pair = flux(tw, hb);
        let mut e: f64 = v.b - goal;
        if (e).abs() <= 4e-15 * goal {
            return tw;
        }
        if e < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let mut den: f64 = v.a - 3.0 * v.b;
        let mut p: f64 = x - tw * (e / den);
        let mut u: f64 = (if (p > lo && ((hi == 0.0 || p < hi))) { p } else { ((if hi == 0.0 { x * 4.0 } else { lo + 0.5 * (hi - lo) })) });
        if ((u == lo || u == hi) || u + y == tw) {
            if (den > 0.0 && (e).abs() <= 2e-15 * den) {
                return tw;
            }
            panic!("rheology baseline rejected fixture");
        }
        x = u;
    }
    panic!("rheology baseline rejected fixture");
}

fn flows(count: i32) -> f64 {
    let mut sum: f64 = 0.0;
    for i in 0..count {
        let mut hb: i32 = i & 1;
        let mut r: f64 = 0.33 + 0.001953125 * ((i & 31) as f64);
        let mut dp: f64 = 10.0 + 0.0625 * (((i * 13) & 1023) as f64);
        let mut rad: f64 = 0.5 * r;
        let mut geom: f64 = 3.141592653589793 * ((r * r) * r);
        let mut q: f64 = geom * flux(rad * dp, hb).b;
        sum += pressure(q / geom, hb) / rad + 9.0 * q;
    }
    return sum;
}

fn extra(v: State) -> f64 {
    let mut t: f64 = (v.x + v.y) + v.z;
    return t / (45.0 - t);
}

fn admissible(v: State, fene: i32) -> bool {
    let mut ax: f64 = 1.0 + v.x;
    let mut ay: f64 = 1.0 + v.y;
    let mut az: f64 = 1.0 + v.z;
    return ((((((((ax).is_finite() && (ay).is_finite()) && (az).is_finite()) && ax > 0.0) && ay > 0.0) && az > 0.0) && v.s * (v.s / ax) < ay) && ((!(fene != 0) || (((v.x + v.y) + v.z < 45.0 && (ax + ay) + az < 48.0)))));
}

fn rhs(v: State, w: f64, fene: i32, ext: bool) -> State {
    let mut ax: f64 = 1.0 + v.x;
    let mut ay: f64 = 1.0 + v.y;
    let mut az: f64 = 1.0 + v.z;
    let mut dx: f64 = (if ext { (2.0 * w) * ax } else { (2.0 * w) * v.s });
    let mut dy: f64 = (if ext { -w * ay } else { 0.0 });
    let mut dz: f64 = (if ext { -w * az } else { 0.0 });
    let mut ds: f64 = (if ext { (0.5 * w) * v.s } else { w * ay });
    if fene != 0 {
        let mut f: f64 = extra(v);
        return State { x: dx - v.x - f * ax, y: dy - v.y - f * ay, z: dz - v.z - f * az, s: ds - v.s - f * v.s };
    }
    let mut a: f64 = 0.275;
    let mut ss: f64 = v.s * v.s;
    return State { x: dx - v.x - a * (ss + v.x * v.x), y: dy - v.y - a * (ss + v.y * v.y), z: dz - v.z - a * (v.z * v.z), s: ds - v.s - a * (v.s * (v.x + v.y)) };
}

fn axpy(v: State, s: f64, a: State) -> State {
    return State { x: v.x + s * a.x, y: v.y + s * a.y, z: v.z + s * a.z, s: v.s + s * a.s };
}

fn rk4(v: State, w: f64, fene: i32, ext: bool, h: f64) -> State {
    if !(admissible(v, fene)) {
        panic!("rheology baseline rejected fixture");
    }
    let mut a: State = rhs(v, w, fene, ext);
    let mut p: State = axpy(v, 0.5 * h, a);
    if !(admissible(p, fene)) {
        panic!("rheology baseline rejected fixture");
    }
    let mut b: State = rhs(p, w, fene, ext);
    let mut q: State = axpy(v, 0.5 * h, b);
    if !(admissible(q, fene)) {
        panic!("rheology baseline rejected fixture");
    }
    let mut c: State = rhs(q, w, fene, ext);
    let mut z: State = axpy(v, h, c);
    if !(admissible(z, fene)) {
        panic!("rheology baseline rejected fixture");
    }
    let mut k: State = rhs(z, w, fene, ext);
    let mut sum: State = axpy(axpy(a, 1.0, k), 2.0, axpy(b, 1.0, c));
    let mut result: State = axpy(v, h / 6.0, sum);
    if !(admissible(result, fene)) {
        panic!("rheology baseline rejected fixture");
    }
    return result;
}

fn startups(count: i32) -> f64 {
    let mut sum: f64 = 0.0;
    for i in 0..count {
        let mut fene: i32 = i & 1;
        let mut ext: bool = (i & 2) != 0;
        let mut w: f64 = 0.2 + 0.00390625 * (((i * 7) & 255) as f64);
        let mut t: f64 = 0.9 + 0.00390625 * (((i * 23) & 127) as f64);
        let mut h: f64 = t / 200.0;
        let mut v: State = State { x: 0.0, y: 0.0, z: 0.0, s: 0.0 };
        for _ in 0..200 {
            v = rk4(v, w, fene, ext, h);
        }
        let mut g: f64 = 1.4 * (1.0 + ((if fene != 0 { extra(v) } else { 0.0 })));
        let mut eta: f64 = (if ext { 0.0 } else { 0.2 + g * (v.s / w) });
        let mut ee: f64 = (if ext { 3.0 * 0.2 + g * ((v.x - v.y) / w) } else { 0.0 });
        let mut shear: f64 = (if ext { 0.0 } else { 0.2 * w + g * v.s });
        let mut n1: f64 = (if ext { w * ee } else { g * (v.x - v.y) });
        let mut n2: f64 = g * (v.y - v.z);
        sum += (shear + 3.0 * n1) + (5.0 * n2 + (7.0 * eta + 11.0 * ee));
    }
    return sum;
}

fn main() {
    assert!(chains(640)>0.0 && flows(640)>0.0 && startups(640)>0.0);
    let start=Instant::now();
    let a=(0.5+10000.0*chains(50000)) as i64; let t1=Instant::now();
    let b=(0.5+10000.0*flows(10000)) as i64; let t2=Instant::now();
    let c=(0.5+10000.0*startups(500)) as i64; let t3=Instant::now();
    println!("{} {} {} {} {} {}",(t1-start).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),a,b,c);
}
