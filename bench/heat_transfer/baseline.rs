//! Scalar Rust implementation of the same ADI, dense radiosity, and rating workloads.
use std::time::Instant;
const N: usize = 64;
const S: usize = 32;

fn mix(h: u64, x: f64) -> u64 {
    (65599 * h + (0.5 + 1e6 * (x + 10000.0)) as u64) % 1_000_000_007
}

fn sweep(u: &[f64; N * N], out: &mut [f64; N * N], inv: &[f64; N], up: &[f64; N], r: f64) {
    for row in 0..N {
        let mut p = 0.0;
        for i in 0..N {
            let j = row * N + i;
            let x = u[j];
            let a = if row > 0 { u[j - N] } else { 0.0 };
            let b = if row + 1 < N { u[j + N] } else { 0.0 };
            p = inv[i] * ((x + r * ((a - x) + (b - x))) + r * p);
            out[i * N + row] = p;
        }
        p = 0.0;
        for i in (0..N).rev() {
            let j = i * N + row;
            p = out[j] + up[i] * p;
            out[j] = p;
        }
    }
}

fn adi() -> u64 {
    let mut u = [0.0; N * N];
    let mut v = [0.0; N * N];
    let mut inv = [0.0; N];
    let mut up = [0.0; N];
    let dx = 1.0 / (N + 1) as f64;
    let r = (0.5 * 0.000035 / dx) / dx;
    let mut p = 0.0;
    for i in 0..N {
        inv[i] = 1.0 / (1.0 + r * (2.0 - p));
        up[i] = r * inv[i];
        p = up[i];
    }
    for (i, x) in u.iter_mut().enumerate() {
        *x = (i % 97 + 1) as f64 / 97.0;
    }
    for _ in 0..200 {
        sweep(&u, &mut v, &inv, &up, r);
        sweep(&v, &mut u, &inv, &up, r);
    }
    u.into_iter().fold(0, mix)
}

fn enclosure(k: usize, mut h: u64) -> u64 {
    let (mut w, mut j, mut q, mut t, mut eps) = ([[0.0; S + 1]; S], [0.0; S], [0.0; S], [0.0; S], [0.0; S]);
    let f = 1.0 / (S - 1) as f64;
    for i in 0..S {
        let fixed = i % 5 != 0;
        t[i] = 285.0 + ((i * 17 + k * 7) % 43) as f64;
        eps[i] = 0.55 + 0.025 * (i % 11) as f64;
        let e = if fixed { eps[i] } else { 0.0 };
        let mut s = 0.0;
        for a in 0..S {
            if i != a { s += f; }
            w[i][a] = -(1.0 - e) * f;
        }
        w[i][i] = e + (1.0 - e) * s;
        let z = t[i] * t[i];
        w[i][S] = if fixed { e * ((5.670374419e-8 * z) * z) } else { 0.5 * (((i + k) % 13) as f64 - 6.0) };
    }
    for a in 0..S {
        for i in a + 1..S {
            let factor = w[i][a] / w[a][a];
            if factor != 0.0 {
                for b in a + 1..=S { w[i][b] -= factor * w[a][b]; }
            }
        }
    }
    for i in (0..S).rev() {
        let mut v = w[i][S];
        for a in i + 1..S { v -= w[i][a] * j[a]; }
        j[i] = v / w[i][i];
    }
    for i in 0..S {
        for a in 0..S {
            if a != i { q[i] += f * (j[i] - j[a]); }
        }
        if i % 5 == 0 {
            let watts = 0.5 * (((i + k) % 13) as f64 - 6.0);
            t[i] = (j[i] + (1.0 - eps[i]) * (watts / eps[i])).sqrt().sqrt() / 0.015431314912411889;
        }
    }
    for x in j.into_iter().chain(q).chain(t) { h = mix(h, x); }
    h
}

fn em(x: f64) -> f64 { -(-x).exp_m1() }
fn loss(x: f64) -> f64 { -(-x).ln_1p() }

fn cross(a: f64, b: f64) -> f64 {
    if b == 0.0 { return em(a); }
    let (mut pa, mut pb) = (a * (-a).exp(), (-b).exp());
    let (mut ca, mut cb, mut s, mut corr) = (em(a), em(b) / b, 0.0, 0.0);
    let end = (18.0 + (b + 12.0 * (b + 1.0).sqrt())) as usize;
    for i in 0..end {
        if ca <= 0.0 || cb <= 0.0 { break; }
        let d = ca * cb - corr;
        let v = s + d;
        corr = (v - s) - d;
        s = v;
        ca -= pa;
        cb -= pb;
        pa *= a / (i as f64 + 2.0);
        pb *= b / (i as f64 + 2.0);
    }
    s
}

fn effectiveness(kind: usize, n: f64, c: f64) -> f64 {
    if c == 0.0 { return em(n); }
    match kind {
        0 => {
            let d = 1.0 - c;
            if d == 0.0 { return n / (1.0 + n); }
            let z = em(n * d) / d;
            z / (1.0 + c * z)
        }
        1 => em(n * (1.0 + c)) / (1.0 + c),
        2 => {
            let d = (1.0 + c * c).sqrt();
            let z = em(n * d);
            2.0 * z / ((1.0 + c) * z + d * (2.0 - z))
        }
        3 => cross(n, n * c),
        4 => em(c * em(n)) / c,
        _ => em(em(c * n) / c),
    }
}

fn cross_inverse(e: f64, c: f64) -> f64 {
    let (mut lo, mut hi) = (0.0, 2.0 * e);
    loop {
        let y = cross(hi, hi * c);
        if y == e { return hi; }
        if y > e { break; }
        if hi == 512.0 { return -1.0; }
        lo = hi;
        hi = (2.0 * hi).min(512.0);
    }
    for left in (0..=60).rev() {
        let x = 0.5 * (lo + hi);
        let y = cross(x, x * c);
        if left == 0 || x == lo || x == hi || y == e { return x; }
        if y < e { lo = x; } else { hi = x; }
    }
    unreachable!()
}

fn inverse(kind: usize, e: f64, c: f64) -> f64 {
    if c == 0.0 { return loss(e); }
    match kind {
        0 => {
            let a = e / (1.0 - c * e);
            let d = 1.0 - c;
            if d == 0.0 { a } else { loss(a * d) / d }
        }
        1 => loss(e * (1.0 + c)) / (1.0 + c),
        2 => {
            let d = (1.0 + c * c).sqrt();
            let z = 2.0 - e * ((1.0 + c) - d);
            loss((2.0 * (e * d)) / z) / d
        }
        3 => cross_inverse(e, c),
        4 => loss(loss(c * e) / c),
        _ => loss(c * loss(e)) / c,
    }
}

fn planck(lt: f64) -> f64 {
    let x = 14387.768775039337 / lt;
    let scale = 0.15398973382026504;
    if x <= 1.0 {
        let z = x * x;
        let b = -1.784042261222412e-14 + z * 4.088600979179926e-16;
        let c = -3.522793425791662e-11 + z * (7.872080312167458e-13 + z * b);
        let d = -7.515632515632516e-8 + z * (1.6059043836821615e-9 + z * c);
        let e = -0.0001984126984126984 + z * (3.6743092298647854e-6 + z * d);
        return 1.0 - scale * ((z * x) * ((0.3333333333333333 - 0.125 * x) + z * (0.016666666666666666 + z * e)));
    }
    let e = (-x).exp();
    let (mut en, mut s, mut c) = (e, 0.0, 0.0);
    for n in 1..=64 {
        let f = n as f64;
        let ff = f * f;
        let z = x * f;
        let p = 6.0 + z * (6.0 + z * (3.0 + z));
        let v = en * p / (ff * ff);
        let d = v - c;
        let w = s + d;
        c = (w - s) - d;
        s = w;
        if v < 2.0e-18 { break; }
        en *= e;
    }
    scale * s
}

fn rating(i: usize, h: u64) -> u64 {
    let kind = i % 6;
    let c = [0.0, 0.25, 0.5, 0.999999, 1.0][i % 5];
    let n = (i % 471 + 1) as f64 / 400.0;
    let e = effectiveness(kind, n, c);
    mix(mix(mix(h, e), inverse(kind, e, c)), planck(1900.0 + ((i * 17) % 21000) as f64))
}

fn work(w: &str) -> u64 {
    match w {
        "adi" => adi(),
        "radiosity" => (0..100).fold(0, |h, i| enclosure(i, h)),
        "rating" => (0..20000).fold(0, |h, i| rating(i, h)),
        _ => panic!("unknown workload"),
    }
}

fn main() {
    let w = std::env::args().nth(1).expect("workload argument");
    let warm = work(&w);
    let start = Instant::now();
    let got = work(&w);
    let elapsed = start.elapsed().as_nanos();
    assert_eq!(warm, got);
    println!("{w} {elapsed} {got}");
}
