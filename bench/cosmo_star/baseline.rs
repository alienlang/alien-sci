// Matched scalar FLRW, TOV and Voigt baselines. All numerical state is binary64.
use std::time::Instant;
type Pair = (f64, f64);
type Triple = (f64, f64, f64);
fn fail() -> ! { panic!("stellar integration budget exceeded"); }

const NODES: [f64; 4] = [
    0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363,
];
const WEIGHTS: [f64; 4] = [
    0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
];
const COEF: [f64; 48] = [
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17, 4.336469876763116e-17,
    2.10357809007448e-17, 7.068313479639792e-20, 3.859105048166247e-16, 7.253797548522926e-16,
    -1.8792328220691556e-15, -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14, 2.2154187772000165e-12,
    3.4253340904418414e-12, -1.1935451266839411e-11, -4.386586767527037e-11, 2.162200234796574e-11,
    3.8794220773032034e-10, 5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07, 1.949433746724146e-07,
    -1.9445657790098968e-06, -9.475638240450828e-06, -1.905446161911202e-05, 1.7506316371117585e-05,
    0.0003078691364088904, 0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047, 0.2897998907960481,
    0.49225702391399057, 0.7780624191484228, 1.149220464539778, 1.5913084691178003,
    2.0707599716742915, 2.5370484874446904, 2.9304498956237564, 3.194064589395071,
];

fn lost(s: f64) -> f64 {
    if s < 0.001 {
        return s * (1.0 + (s * ((-0.5) + (s * (0.16666666666666666 + (s * ((-0.041666666666666664) + (s * 0.008333333333333333))))))));
    }
    1.0 - f64::exp(-s)
}

fn inv_e2(s: f64) -> f64 {
    let od: f64 = 1.0 - ((0.31 + 9e-05) + 0.04);
    let p: f64 = 1.0 + (3.0 * ((-0.88) + 0.23));
    1.0 / f64::sqrt((((0.31 * f64::exp(s)) + (9e-05 * f64::exp(2.0 * s))) + 0.04) + (od * f64::exp((p * s) - ((3.0 * 0.23) * lost(s)))))
}

fn gauss(lo: f64, hi: f64) -> Pair {
    let h: f64 = 0.5 * (hi - lo);
    let mid: f64 = lo + h;
    let mut dc: f64 = 0.0;
    let mut tl: f64 = 0.0;
    let mut j: i64 = 0;
    while j < 4 {
        let d: f64 = h * NODES[j as usize];
        let l: f64 = mid - d;
        let u: f64 = mid + d;
        let a: f64 = inv_e2(l);
        let b: f64 = inv_e2(u);
        dc = dc + (WEIGHTS[j as usize] * (a + b));
        tl = tl + (WEIGHTS[j as usize] * ((a * f64::exp(-l)) + (b * f64::exp(-u))));
        j = j + 1;
    }
    ((h * dc), (h * tl))
}

fn integrate(lo: f64, hi: f64, d0: f64, t0: f64) -> Pair {
    let mid: f64 = lo + (0.5 * (hi - lo));
    let a: Pair = gauss(lo, mid);
    let b: Pair = gauss(mid, hi);
    let dc: f64 = a.0 + b.0;
    let tl: f64 = a.1 + b.1;
    if (f64::abs(d0 - dc) <= (3e-15 * dc)) && (f64::abs(t0 - tl) <= (3e-15 * tl)) {
        return (dc, tl);
    }
    let l: Pair = integrate(lo, mid, a.0, a.1);
    let r: Pair = integrate(mid, hi, b.0, b.1);
    ((l.0 + r.0), (l.1 + r.1))
}

fn hash_lane(h: i64, v: f64, scale: f64) -> i64 {
    let q: i64 = ((v * scale) + 0.25) as i64;
    ((h ^ q) * 16777619) & 4294967295
}

fn catalog_row(i: i64, mut h: i64) -> i64 {
    let z: f64 = 0.01 + ((i as f64) / 3072.0);
    let a: f64 = 1.0 + z;
    let end: f64 = f64::ln(a) * (z / (a - 1.0));
    let p: Pair = gauss(0.0, end);
    let q: Pair = integrate(0.0, end, p.0, p.1);
    let chi: f64 = q.0;
    let u: f64 = chi * (0.04 * chi);
    let x: f64 = f64::sqrt(u);
    let trans: f64;
    let shape: f64;
    if u < 0.01 {
        trans = chi * (1.0 + (u * (0.16666666666666666 + (u * (0.008333333333333333 + (u * (0.0001984126984126984 + (u * 2.7557319223985893e-06))))))));
    } else {
        let em: f64 = f64::exp(x);
        trans = (0.5 * (em - (1.0 / em))) / f64::sqrt(0.04);
    }
    if x < 0.1 {
        shape = 0.3333333333333333 + (u * (0.06666666666666667 + (u * (0.006349206349206349 + (u * (0.0003527336860670194 + (u * 1.282667949334616e-05)))))));
    } else {
        let ev: f64 = f64::exp(2.0 * x);
        shape = ((0.5 * (ev - (1.0 / ev))) - (2.0 * x)) / (4.0 * (x * u));
    }
    let dh: f64 = 299792.458 / 67.66;
    let dc: f64 = dh * chi;
    let dm: f64 = dh * trans;
    let dl: f64 = a * dm;
    let vol: f64 = (12.566370614359172 * (dc * (dc * dc))) * shape;
    let mag: f64 = 25.0 + (2.171472409516259 * f64::ln(dl));
    let t: f64 = q.1 * (977.7922216807892 / 67.66);
    h = hash_lane(h, dc, 1000.0);
    h = hash_lane(h, dm, 1000.0);
    h = hash_lane(h, dl, 1000.0);
    h = hash_lane(h, dm / a, 1000.0);
    h = hash_lane(h, mag, 1000000.0);
    h = hash_lane(h, vol, 1e-05);
    hash_lane(h, t, 1000000.0)
}

fn radial(r: f64, th: f64, v: f64, sigma: f64) -> Pair {
    let u: f64 = f64::max(0.0, th);
    let sn: f64 = 2.0 * sigma;
    let r2: f64 = r * r;
    let dv: f64 = r2 * (u * (1.0 + (sigma * u)));
    let den: f64 = r2 * (1.0 - ((2.0 * sn) * (v / r)));
    let num: f64 = (1.0 + (sn * u)) * (v + ((sigma * u) * (r2 * (r * u))));
    (((-num) / den), dv)
}

fn deriv(x: f64, y: f64, v: f64, sigma: f64, theta0: f64) -> Pair {
    if theta0 == 0.0 {
        return radial(x, y, v, sigma);
    }
    let s2: f64 = x * x;
    let p: Pair = radial(y, theta0 * (s2 * s2), v, sigma);
    let dr: f64 = ((4.0 * theta0) * (x * s2)) / p.0;
    (dr, (dr * p.1))
}

fn rk4(x: f64, y: f64, v: f64, h: f64, sigma: f64, s: f64) -> Pair {
    let half: f64 = 0.5 * h;
    let mid: f64 = x + half;
    let a: Pair = deriv(x, y, v, sigma, s);
    let b: Pair = deriv(mid, y + (half * a.0), v + (half * a.1), sigma, s);
    let c: Pair = deriv(mid, y + (half * b.0), v + (half * b.1), sigma, s);
    let d: Pair = deriv(x + h, y + (h * c.0), v + (h * c.1), sigma, s);
    ((y + ((h / 6.0) * ((a.0 + d.0) + (2.0 * (b.0 + c.0))))), (v + ((h / 6.0) * ((a.1 + d.1) + (2.0 * (b.1 + c.1))))))
}

fn rk_pair(x: f64, y: f64, v: f64, h: f64, sigma: f64, s: f64) -> Triple {
    let half: f64 = 0.5 * h;
    let a: Pair = rk4(x, y, v, h, sigma, s);
    let b: Pair = rk4(x, y, v, half, sigma, s);
    let c: Pair = rk4(x + half, b.0, b.1, half, sigma, s);
    let dy: f64 = c.0 - a.0;
    let dv: f64 = c.1 - a.1;
    let e: f64 = f64::max(f64::abs(dy) / (1e-300 + f64::abs(c.0)), f64::abs(dv) / (1e-300 + f64::abs(c.1)));
    ((c.0 + (dy / 15.0)), (c.1 + (dv / 15.0)), e)
}

fn star_row(i: i64, mut h0: i64) -> i64 {
    let pc: f64 = 0.0001 + ((i as f64) / 2048.0);
    let rho: f64 = f64::exp(f64::ln(pc) / 2.0);
    let sigma: f64 = pc / rho;
    let sn: f64 = 2.0 * sigma;
    let v3: f64 = (1.0 + sigma) / 3.0;
    let t2: f64 = (-0.5) * ((1.0 + sn) * (v3 + sigma));
    let mut x: f64 = 0.0001 / f64::sqrt(1.0 - t2);
    let x2: f64 = x * x;
    let mut y: f64 = 1.0 + (t2 * x2);
    let mut v: f64 = (x * x2) * (v3 + (x2 * ((0.2 * t2) * (1.0 + sn))));
    let mut h: f64 = 0.25 * x;
    let mut left: i64 = 65536;
    while (y >= 0.125) && (left > 0) {
        let hd: f64 = f64::min(h, 20.0 - x);
        let p: Triple = rk_pair(x, y, v, hd, sigma, 0.0);
        if (p.2 > 4e-13) || (p.0 <= 0.0) || (p.0 > y) || (p.1 < v) {
            h = 0.5 * hd;
        } else {
            x = x + hd;
            y = p.0;
            v = p.1;
            h = if p.2 < 1.25e-14 { 2.0 * hd } else { hd };
        }
        left = left - 1;
    }
    let mut z: f64 = 1.0;
    h = 0.0625;
    while (z > 0.0) && (left > 0) {
        let d: f64 = f64::min(h, z);
        let q: Triple = rk_pair(z, x, v, -d, sigma, y);
        if (q.2 > 4e-13) || (q.0 < x) || (q.1 < v) {
            h = 0.5 * d;
        } else {
            z = z - d;
            x = q.0;
            v = q.1;
            h = if q.2 < 1.25e-14 { 2.0 * d } else { d };
        }
        left = left - 1;
    }
    if (left == 0) || (x > 20.0) {
        fail();
    }
    let a: f64 = 0.28209479177387814 * (f64::sqrt(sn) / f64::sqrt(rho));
    h0 = hash_lane(h0, a * x, 1000000.0);
    h0 = hash_lane(h0, a * (sn * v), 1000000.0);
    h0 = hash_lane(h0, (2.0 * sn) * (v / x), 1000000.0);
    h0 = hash_lane(h0, x, 1000000.0);
    hash_lane(h0, v, 1000000.0)
}

fn core(a: f64, x: f64) -> f64 {
    let dr: f64 = 5.825901260487881 + a;
    let sw: bool = dr < x;
    let r: f64 = if sw { (-dr) / x } else { (-x) / dr };
    let u0: f64 = if sw { (-1.0) / x } else { 1.0 / dr };
    let den: f64 = 1.0 + (r * r);
    let ar: f64 = if sw { (u0 * r) / den } else { u0 / den };
    let ai: f64 = if sw { (-u0) / den } else { ((-u0) * r) / den };
    let u: f64 = (11.651802520975762 * ar) - 1.0;
    let v: f64 = 11.651802520975762 * ai;
    let mut p: f64 = 0.0;
    let mut q: f64 = 0.0;
    let mut i: i64 = 0;
    while i < 48 {
        let s: f64 = (v * p) + (u * q);
        p = ((u * p) - (v * q)) + COEF[i as usize];
        q = s;
        i = i + 1;
    }
    let wr: f64 = (p * ((ar * ar) - (ai * ai))) - (q * (2.0 * (ar * ai)));
    f64::max(0.0, 0.5641895835477563 * (ar + (3.544907701811032 * wr)))
}

fn wing(a: f64, u: f64) -> f64 {
    let s: f64 = f64::max(a, u);
    let x: f64 = u / s;
    let y: f64 = a / s;
    let d: f64 = (x * x) + (y * y);
    let b: f64 = (x / d) / s;
    let a0: f64 = (y / d) / s;
    let w: f64 = 0.5 * ((b * b) - (a0 * a0));
    let w0: f64 = -(a0 * (a0 * b));
    let mut re: f64 = 1.0;
    let mut im: f64 = 0.0;
    let mut total: f64 = 1.0;
    let mut i: i64 = 1;
    while i < 13 {
        let mul: f64 = ((2 * i) - 1) as f64;
        let p: f64 = mul * ((re * w) - (im * w0));
        let q: f64 = mul * ((im * w) - (re * b));
        re = p;
        im = q;
        total = total + (p - (b * q));
        i = i + 1;
    }
    a0 * (0.5641895835477563 * total)
}

fn spectrum_row(i: i64, h: i64) -> i64 {
    let k: i64 = 1 + (i / 1000);
    let a: f64 = if (k % 8) != 0 { (k as f64) / 256.0 } else { k as f64 };
    let x: f64 = if (i % 2) == 0 { ((i % 1000) as f64) / 80.0 } else { (i % 1000) as f64 };
    let p: f64 = if f64::max(a, x) > 12.0 { wing(a, x) } else { core(a, x) };
    hash_lane(h, p, 10000000.0)
}

fn catalog() -> i64 {
    let mut h: i64 = 2166136261;
    let mut i: i64 = 0;
    while i < 25000 {
        h = catalog_row(i, h);
        i = i + 1;
    }
    h
}

fn stars() -> i64 {
    let mut h: i64 = 2166136261;
    let mut i: i64 = 0;
    while i < 200 {
        h = star_row(i, h);
        i = i + 1;
    }
    h
}

fn spectrum() -> i64 {
    let mut h: i64 = 2166136261;
    let mut i: i64 = 0;
    while i < 100000 {
        h = spectrum_row(i, h);
        i = i + 1;
    }
    h
}

fn main() {
    let work = match std::env::args().nth(1).as_deref() {
        Some("catalog") => catalog,
        Some("stars") => stars,
        Some("spectrum") => spectrum,
        _ => std::process::exit(2),
    };
    let t0 = Instant::now();
    let digest = work();
    println!("{:.9} {}", t0.elapsed().as_secs_f64() * 1000.0, digest);
}
