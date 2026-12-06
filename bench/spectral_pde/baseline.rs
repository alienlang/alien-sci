//! Standalone Rust Fourier PDE baseline (no Cargo packages).
use std::cell::RefCell;
use std::ops::{Add, Mul, Sub};
use std::time::Instant;

const TAU: f64 = std::f64::consts::TAU;

#[derive(Clone, Copy, Default)]
struct Z(f64, f64);

impl Z {
    fn phase(x: f64) -> Self {
        let (s, c) = x.sin_cos();
        Z(c, s)
    }
    fn norm(self) -> f64 {
        self.0 * self.0 + self.1 * self.1
    }
    fn conj(self) -> Self {
        Z(self.0, -self.1)
    }
    fn exp(self) -> Self {
        Z::phase(self.1) * self.0.exp()
    }
    fn inv(self) -> Self {
        self.conj() * self.norm().recip()
    }
}

impl Add for Z {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Z(self.0 + rhs.0, self.1 + rhs.1)
    }
}
impl Sub for Z {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Z(self.0 - rhs.0, self.1 - rhs.1)
    }
}
impl Mul for Z {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Z(
            self.0 * rhs.0 - self.1 * rhs.1,
            self.0 * rhs.1 + self.1 * rhs.0,
        )
    }
}
impl Mul<f64> for Z {
    type Output = Self;
    fn mul(self, rhs: f64) -> Self {
        Z(self.0 * rhs, self.1 * rhs)
    }
}

struct Plan {
    n: usize,
    ny: usize,
    rev: Vec<usize>,
    roots: [Vec<Z>; 2],
    scratch: RefCell<Vec<Z>>,
}

impl Plan {
    fn new(n: usize, ny: usize) -> Self {
        let mut rev = vec![0; n];
        for i in 1..n {
            rev[i] = (rev[i / 2] >> 1) | ((i & 1) * (n / 2));
        }
        let roots: Vec<_> = (0..n / 2)
            .map(|i| Z::phase(-TAU * i as f64 / n as f64))
            .collect();
        let inverse = roots.iter().map(|&w| w.conj()).collect();
        let scratch = RefCell::new(if ny > 1 { vec![Z::default(); n * ny] } else { Vec::new() });
        Self { n, ny, rev, roots: [roots, inverse], scratch }
    }

    // Select twiddles before entering this unit-stride kernel.
    fn axis(&self, v: &mut [Z], roots: &[Z], scale: f64) {
        for (i, &j) in self.rev.iter().enumerate() {
            if j > i {
                v.swap(i, j);
            }
        }
        let mut m = 2;
        while m <= self.n {
            let (half, step) = (m / 2, self.n / m);
            for block in v.chunks_exact_mut(m) {
                let (low, high) = block.split_at_mut(half);
                for (j, (a, b)) in low.iter_mut().zip(high).enumerate() {
                    let k = roots[j * step] * *b;
                    *b = *a - k;
                    *a = *a + k;
                }
            }
            m *= 2;
        }
        if scale != 1.0 {
            for z in v.iter_mut() {
                *z = *z * scale;
            }
        }
    }

    fn fft(&self, v: &mut [Z], inverse: bool) {
        let roots = &self.roots[usize::from(inverse)];
        let scale = if inverse { (self.n as f64).recip() } else { 1.0 };
        for row in v.chunks_exact_mut(self.n) {
            self.axis(row, roots, scale);
        }
        if self.ny > 1 {
            let mut scratch = self.scratch.borrow_mut();
            transpose(&mut scratch, v, self.n);
            for row in scratch.chunks_exact_mut(self.n) {
                self.axis(row, roots, scale);
            }
            transpose(v, &scratch, self.n);
        }
    }
}

// A reusable cache-tiled transpose keeps both butterfly passes contiguous.
fn transpose(out: &mut [Z], input: &[Z], n: usize) {
    const TILE: usize = 16;
    for y in (0..n).step_by(TILE) {
        for x in (0..n).step_by(TILE) {
            for i in y..(y + TILE).min(n) {
                for j in x..(x + TILE).min(n) {
                    out[j * n + i] = input[i * n + j];
                }
            }
        }
    }
}

#[derive(Clone, Copy, Default)]
struct Weights {
    e: f64,
    eh: f64,
    q: f64,
    f1: f64,
    f2: f64,
    f3: f64,
}

fn contour(z: f64, h: f64, roots: &[Z]) -> Weights {
    let mut w = Weights {
        e: z.exp(),
        eh: (0.5 * z).exp(),
        ..Default::default()
    };
    if z == 0.0 {
        w.q = h / 2.0;
        w.f1 = h / 6.0;
        w.f2 = w.f1;
        w.f3 = w.f1;
        return w;
    }
    let one = Z(1., 0.);
    for &r in roots {
        let x = Z(z, 0.) + r;
        let inv = x.inv();
        let p1 = (x.exp() - one) * inv;
        let p2 = (p1 - one) * inv;
        let p3 = (p2 - Z(0.5, 0.)) * inv;
        w.q += (((x * 0.5).exp() - one) * inv).0;
        w.f1 += (p1 - p2 * 3.0 + p3 * 4.0).0;
        w.f2 += (p2 - p3 * 2.0).0;
        w.f3 += (p3 * 4.0 - p2).0;
    }
    let s = h / roots.len() as f64;
    w.q *= s;
    w.f1 *= s;
    w.f2 *= s;
    w.f3 *= s;
    w
}

struct Mode {
    dx: Z,
    dp: Z,
    k2: f64,
    keep: bool,
    w: Weights,
}

fn rhs(out: &mut [Z], v: &[Z], scratch: &mut [Z], m: &[Mode], p: &Plan) {
    if p.ny == 1 {
        out.copy_from_slice(v);
        p.fft(out, true);
        for z in out.iter_mut() {
            *z = Z(z.0 * z.0, 0.);
        }
        p.fft(out, false);
        for (z, k) in out.iter_mut().zip(m) {
            *z = if k.keep { *z * (k.dx * -0.5) } else { Z(0., 0.) };
        }
    } else {
        for i in 0..v.len() {
            out[i] = m[i].dx * v[i];
            scratch[i] = m[i].dp * v[i];
        }
        p.fft(out, true);
        p.fft(scratch, true);
        for (z, s) in out.iter_mut().zip(scratch) {
            *z = Z(s.0 * z.1 - s.1 * z.0, 0.);
        }
        p.fft(out, false);
        out[0] = Z(0., 0.);
        for (z, k) in out.iter_mut().zip(m) {
            if !k.keep {
                *z = Z(0., 0.);
            }
        }
    }
}

fn etd(v: &mut [Z], m: &[Mode], p: &Plan, steps: usize) {
    let mut slots: [_; 8] = std::array::from_fn(|_| vec![Z::default(); v.len()]);
    let [a, b, c, nv, na, nb, nc, tmp] = &mut slots;
    p.fft(v, false);
    for (z, k) in v.iter_mut().zip(m) {
        if !k.keep {
            *z = Z(0., 0.);
        }
    }
    for _ in 0..steps {
        rhs(nv, v, tmp, m, p);
        for (i, k) in m.iter().enumerate() {
            a[i] = v[i] * k.w.eh + nv[i] * k.w.q;
        }
        rhs(na, a, tmp, m, p);
        for (i, k) in m.iter().enumerate() {
            b[i] = v[i] * k.w.eh + na[i] * k.w.q;
        }
        rhs(nb, b, tmp, m, p);
        for (i, k) in m.iter().enumerate() {
            c[i] = a[i] * k.w.eh + (nb[i] * 2.0 - nv[i]) * k.w.q;
        }
        rhs(nc, c, tmp, m, p);
        for (i, k) in m.iter().enumerate() {
            let w = k.w;
            v[i] = (v[i] * w.e + nv[i] * w.f1) + ((na[i] + nb[i]) * (2.0 * w.f2) + nc[i] * w.f3);
        }
    }
    p.fft(v, true);
}

fn nls(v: &mut [Z], m: &[Mode], p: &Plan, dt: f64, steps: usize) {
    let h1 = 1.3512071919596578 * dt;
    let h0 = -1.7024143839193153 * dt;
    let a: Vec<_> = m.iter().map(|k| Z::phase(-0.25 * h1 * k.k2)).collect();
    let b: Vec<_> = m.iter().map(|k| Z::phase(-0.25 * (h0 + h1) * k.k2)).collect();
    p.fft(v, false);
    for _ in 0..steps {
        for (diag, h) in [(&a, h1), (&b, h0), (&b, h1)] {
            for (z, &w) in v.iter_mut().zip(diag) {
                *z = *z * w;
            }
            p.fft(v, true);
            for z in v.iter_mut() {
                *z = *z * Z::phase(h * z.norm());
            }
            p.fft(v, false);
        }
        for (z, &w) in v.iter_mut().zip(&a) {
            *z = *z * w;
        }
    }
    p.fft(v, true);
}

fn wave(i: usize, n: usize) -> f64 {
    (if i < n / 2 { i as isize } else { i as isize - n as isize }) as f64
}

fn sech(x: f64) -> f64 {
    let a = (-x.abs()).exp();
    2.0 * a / (1.0 + a * a)
}

fn initial(p: &Plan, kind: &str, length: f64, dt: f64) -> (Vec<Z>, Vec<Mode>) {
    let roots: Vec<_> = (0..16).map(|i| Z::phase(TAU * (i as f64 + 0.5) / 32.0)).collect();
    (0..p.n * p.ny).map(|i| {
        let j = i % p.n;
        let k = i / p.n;
        let kx = wave(j, p.n);
        let ky = if p.ny == 1 { 0. } else { wave(k, p.ny) };
        let x = TAU / length * kx;
        let k2 = x*x + ky*ky;
        let keep = 3.0 * kx.abs() < p.n as f64 && 3.0 * ky.abs() < p.ny as f64;
        let dx = Z(-ky, x);
        let dp = if i == 0 { Z::default() } else { dx * k2.recip() };
        let a = TAU * j as f64 / p.n as f64;
        let b = TAU * k as f64 / p.ny as f64;
        let (u, w) = match kind {
            "ns" => (Z(0.1*((a+b).cos()+(2.0*a-b).sin()),0.), contour(if keep { -0.01*k2*dt } else { 0. }, dt, &roots)),
            "ks" => (Z(a.cos()+0.1*(2.0*a).sin(),0.), contour(if keep { k2*(1.0-k2)*dt } else { 0. }, dt, &roots)),
            _ => {
                let x = length * j as f64 / p.n as f64;
                (Z::phase(4.0*x)*sech(x-0.375*length)+Z::phase(-4.0*x)*sech(x-0.625*length), Weights::default())
            }
        };
        (u, Mode { dx, dp, k2, keep, w })
    }).unzip()
}

fn quantize(x: f64) -> i64 {
    assert!(x.is_finite() && x.abs() < 1e8);
    (1e6 * x).round() as i64
}

fn report(mut v: Vec<Z>, m: &[Mode], p: &Plan, kind: &str, length: f64, ms: f64) {
    let (mut h, mut a, mut b) = (2166136261u32, 0.0, 0.0);
    for z in &mut v {
        h = h.wrapping_mul(16777619).wrapping_add(quantize(z.0) as u32);
        if kind == "nls" {
            h = h.wrapping_mul(16777619).wrapping_add(quantize(z.1) as u32);
            a += z.norm().powi(2);
        } else {
            a += z.0 * z.0;
            z.1 = 0.;
        }
    }
    if kind != "ks" {
        p.fft(&mut v, false);
        for (i, (z, k)) in v.iter().zip(m).enumerate() {
            if kind == "nls" {
                b += z.norm() * k.k2;
            } else if i != 0 {
                b += z.norm() / k.k2;
            }
        }
    }
    let n = v.len() as f64;
    let e = match kind {
        "ns" => length * TAU / 2.0 * b / (n*n),
        "ks" => length / 2.0 * a / n,
        _ => length / 2.0 * (b/(n*n) - a/n),
    };
    println!("{kind} {ms:.9} {h} {}", quantize(e));
}

fn main() {
    let kind = std::env::args().nth(1).expect("workload: ns, ks, or nls");
    let (n, ny, steps, length, dt) = match kind.as_str() {
        "ns" => (128, 128, 150, TAU, 0.01),
        "ks" => (1024, 1, 400, 32.0, 0.025),
        "nls" => (2048, 1, 400, 80.0, 0.0125),
        _ => panic!("unknown workload"),
    };
    let start = Instant::now();
    let p = Plan::new(n, ny);
    let (mut v, m) = initial(&p, &kind, length, dt);
    if kind == "nls" {
        nls(&mut v, &m, &p, dt, steps);
    } else {
        etd(&mut v, &m, &p, steps);
    }
    report(v, &m, &p, &kind, length, 1000.0 * start.elapsed().as_secs_f64());
}
