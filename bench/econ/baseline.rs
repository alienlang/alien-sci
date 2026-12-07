//! Native Rust baseline using contiguous slices with safe bounds checks.
use std::{env, time::Instant};
const N: usize = 100_000;
const K: usize = 10;
const L: usize = 14;

#[derive(Clone)]
struct Mat {
    n: usize,
    k: usize,
    v: Vec<f64>,
}
impl Mat {
    fn new(n: usize, k: usize) -> Self { Self { n, k, v: vec![0.; n * k] } }
    fn at(&self, i: usize, j: usize) -> f64 { self.v[i * self.k + j] }
    fn set(&mut self, i: usize, j: usize, v: f64) { self.v[i * self.k + j] = v; }
    fn trans(&self) -> Self {
        let mut x = Self::new(self.k, self.n);
        for i in 0..self.n { for j in 0..self.k { x.set(j, i, self.at(i, j)); } }
        x
    }
    fn mul(&self, b: &Self) -> Self {
        assert_eq!(self.k, b.n);
        let mut x = Self::new(self.n, b.k);
        for (row, xv) in self.v.chunks_exact(self.k).zip(x.v.chunks_exact_mut(b.k)) {
            for (&a, bv) in row.iter().zip(b.v.chunks_exact(b.k)) {
                for (dest, &v) in xv.iter_mut().zip(bv) { *dest += a * v; }
            }
        }
        x
    }
    // Direct A^T B with contiguous right-hand slices and no tall transpose.
    fn tmul(&self, b: &Self) -> Self {
        assert_eq!(self.n, b.n);
        let mut c = Self::new(self.k, b.k);
        for (ar, br) in self.v.chunks_exact(self.k).zip(b.v.chunks_exact(b.k)) {
            for (&a, out) in ar.iter().zip(c.v.chunks_exact_mut(b.k)) {
                for (v, &x) in out.iter_mut().zip(br) { *v += a * x; }
            }
        }
        c
    }
    // Accumulate the upper triangle once and mirror it at the end.
    fn cross_sym(&self) -> Self {
        let k = self.k;
        let mut v = Self::new(k, k);
        for row in self.v.chunks_exact(k) {
            for (h, &x) in row.iter().enumerate() {
                for (dst, &y) in v.v[h * (k + 1)..(h + 1) * k].iter_mut().zip(&row[h..]) { *dst += x * y; }
            }
        }
        for h in 0..k { for j in h + 1..k { v.set(j, h, v.at(h, j)); } }
        v
    }
    fn sub(&self, b: &Self) -> Self {
        Self { n: self.n, k: self.k, v: self.v.iter().zip(&b.v).map(|(a, b)| a - b).collect() }
    }
    fn gram(&self, u: &Self) -> Self {
        let mut s = Self::new(self.n, self.k);
        for i in 0..self.n { for j in 0..self.k { s.set(i, j, self.at(i, j) * u.v[i]); } }
        s.cross_sym()
    }
}
fn dot(x: &[f64], y: &[f64]) -> f64 { x.iter().zip(y).map(|(a, b)| a * b).sum() }
fn reflect(v: &[f64], x: &mut [f64], tau: f64) {
    let h = tau * dot(v, x);
    for (a, b) in x.iter_mut().zip(v) { *a -= h * b; }
}
fn qr(x: &Mat) -> (Mat, Mat) {
    let (n, k) = (x.n, x.k);
    let (mut w, mut r, mut qt, mut tau) = (x.trans(), Mat::new(k, k), Mat::new(k, n), vec![0.; k]);
    for j in 0..k {
        let (prev, after) = w.v.split_at_mut((j + 1) * n);
        let v = &mut prev[j * (n + 1)..];
        let (norm, head) = (dot(v, v).sqrt(), v[0]);
        assert!(norm > 0.);
        let diag = if head < 0. { norm } else { -norm };
        tau[j] = 1. - head / diag;
        for a in &mut v[1..] { *a /= head - diag; }
        v[0] = 1.;
        r.set(j, j, diag);
        for (c0, row) in after.chunks_exact_mut(n).enumerate() {
            reflect(v, &mut row[j..], tau[j]);
            r.set(j, c0 + j + 1, row[j]);
        }
    }
    for j in 0..k {
        qt.set(j, j, 1.);
        let out = &mut qt.v[j * n..(j + 1) * n];
        for c in (0..=j).rev() { reflect(&w.v[c * (n + 1)..(c + 1) * n], &mut out[c..], tau[c]); }
    }
    (qt.trans(), r)
}
fn chol(a: &Mat) -> Mat {
    let k = a.n;
    let mut c = Mat::new(k, k);
    for i in 0..k {
        for j in 0..=i {
            let v = a.at(i, j) - dot(&c.v[i * k..i * k + j], &c.v[j * k..j * k + j]);
            if i == j { assert!(v > 0.); }
            c.set(i, j, if i == j { v.sqrt() } else { v / c.at(j, j) });
        }
    }
    c
}
fn solve(a: &Mat, b: &Mat, upper: bool) -> Mat {
    let mut x = Mat::new(b.n, b.k);
    for row in 0..a.n {
        let i = if upper { a.n - row - 1 } else { row };
        for j in 0..b.k {
            let mut v = b.at(i, j);
            for h in if upper { i + 1..a.n } else { 0..i } { v -= a.at(i, h) * x.at(h, j); }
            x.set(i, j, v / a.at(i, i));
        }
    }
    x
}
fn inverse(a: &Mat, upper: bool) -> Mat {
    let mut eye = Mat::new(a.n, a.n);
    for i in 0..a.n { eye.set(i, i, 1.); }
    solve(a, &eye, upper)
}
fn fit(x: &Mat, y: &Mat, basis: Option<&Mat>) -> (Mat, Mat) {
    let (q, r) = qr(x);
    let ri = inverse(&r, true);
    let a = q.mul(&ri.trans());
    (ri.mul(&q.tmul(y)), if let Some(b) = basis { b.mul(&a) } else { a })
}
struct Data { x: Mat, y: Mat, z: Mat, t: Mat, m0: Mat, m1: Mat }
fn draw(i: usize, j: usize) -> f64 {
    let k = (i * 32 + j + 1) as u64;
    let a = ((k ^ (k >> 16)) * 83492791) & 0x7fffffff;
    let b = ((a ^ (a >> 13)) * 742193) & 0x7fffffff;
    (b ^ (b >> 16)) as f64 / 1073741824. - 1.
}
fn fixture(job: &str) -> Data {
    let mut d = Data { x: Mat::new(N,K), y: Mat::new(N,1), z: Mat::new(if job == "iv" {N} else {0},L),
        t: Mat::new(N,1), m0: Mat::new(N,1), m1: Mat::new(N,1) };
    for i in 0..N {
        let noise = draw(i, 15);
        for j in 0..K {
            d.x.set(i, j, if job != "panel" && j == 0 { 1. } else if job == "iv" {
                draw(i, j) + 0.2 * draw(i, j + 4) + 0.35 * noise
            } else { draw(i, j) });
        }
        d.y.v[i] = match job {
            "panel" => {
                let (u, p) = ((i / 200) as f64, (i % 200) as f64);
                (1. + 0.0001 * u) * d.x.at(i,0) - 0.4 * d.x.at(i,1) + 0.005 * u + 0.005 * p + 0.5 * draw(i,14)
            }
            "iv" => {
                for j in 0..L { d.z.set(i,j,if j == 0 {1.} else {draw(i,j)}); }
                1.5*d.x.at(i,1) - 0.75*d.x.at(i,2) + 0.25*d.x.at(i,9) + noise*(1.+0.1*draw(i,1)) + 0.4*draw(i,16)
            }
            _ => {
                let t = draw(i,16) < 0.4*d.x.at(i,1) - 0.2*d.x.at(i,2);
                d.t.v[i] = if t {1.} else {0.};
                d.m0.v[i] = 0.3 + 0.8*d.x.at(i,1);
                d.m1.v[i] = d.m0.v[i] + (1.3 + 0.3*d.x.at(i,3));
                (if t {d.m1.v[i]} else {d.m0.v[i]}) + 0.4*noise
            }
        };
    }
    d
}
fn mix(h: i64, x: f64, scale: f64) -> i64 {
    assert!(x.is_finite());
    (h * 65599 + (x * scale).round() as i64) & 0x7fffffff
}
fn hash(h: i64, v: &Mat, scale: f64) -> i64 { v.v.iter().fold(h, |a, &x| mix(a, x, scale)) }
fn group(i: usize, side: bool) -> usize { if side {i % 200} else {i / 200} }
fn project(v: &mut [f64], side: bool) -> f64 {
    let groups = if side {200} else {500};
    let mut sum = vec![0.; groups];
    let mut count = vec![0; groups];
    for (i, &x) in v.iter().enumerate() { let g = group(i,side); sum[g] += x; count[g] += 1; }
    let mut peak: f64 = 0.;
    for (a, n) in sum.iter_mut().zip(count) { *a /= n as f64; peak = peak.max(a.abs()); }
    for (i, x) in v.iter_mut().enumerate() { *x -= sum[group(i,side)]; }
    peak
}
fn within(x: &Mat) -> Mat {
    let mut a = x.clone();
    for j in 0..x.k {
        let mut v: Vec<_> = (0..N).map(|i| x.at(i,j)).collect();
        let tol = v.iter().fold(0.0_f64, |a, &b| a.max(b.abs())) * 2e-15;
        let mut steps = 0;
        while project(&mut v,false).max(project(&mut v,true)) > tol { steps += 1; assert!(steps < 500); }
        for (i, w) in v.into_iter().enumerate() { a.set(i,j,w); }
    }
    a
}
fn panel(d: &Data) -> i64 {
    let x = within(&d.x); let y = within(&d.y);
    let (b,a) = fit(&x,&y,None);
    let u = y.sub(&x.mul(&b));
    let mut s = Mat::new(500,K);
    for i in 0..N { for j in 0..K { s.v[(i/200)*K+j] += a.at(i,j)*u.v[i]; } }
    let mut v = s.cross_sym();
    let scale = (500./499.)*((N-1) as f64/(N-K-699) as f64);
    for x in &mut v.v { *x *= scale; }
    hash(hash(19,&b,1e7),&v,1e9)
}
fn iv(d: &Data) -> i64 {
    let (q,_) = qr(&d.z);
    let (dx,dy) = (q.tmul(&d.x),q.tmul(&d.y));
    let mx = d.x.sub(&q.mul(&dx));
    let (b,a) = fit(&dx,&dy,Some(&q));
    let u = d.y.sub(&d.x.mul(&b));
    let w = inverse(&chol(&q.gram(&u)),false);
    let (g,c) = fit(&w.mul(&dx),&w.mul(&dy),Some(&q.mul(&w.trans())));
    let v = d.y.sub(&d.x.mul(&g));
    let wg = w.mul(&q.tmul(&v)); let qa = q.tmul(&u);
    let mut h = hash(hash(hash(hash(19,&b,1e7),&a.gram(&u),1e9),&g,1e7),&c.gram(&v),1e9);
    h = mix(mix(h,dot(&wg.v,&wg.v),1e7),N as f64*dot(&qa.v,&qa.v)/dot(&u.v,&u.v),1e7);
    for j in 1..K {
        let ex: f64 = (1..L).map(|i| dx.at(i,j).powi(2)).sum();
        let rss: f64 = (0..N).map(|i| mx.at(i,j).powi(2)).sum();
        h = mix(h, ex/rss*((N-L) as f64/(L-1) as f64), 1e5);
    }
    h
}
struct State { p: Mat, g: Mat, w: Mat, loss: f64 }
fn state(d: &Data, b: &Mat) -> State {
    let eta = d.x.mul(b);
    let mut s = State {p:Mat::new(N,1),g:Mat::new(N,1),w:Mat::new(N,1),loss:0.25*dot(&b.v,&b.v)};
    for (i, a) in eta.v.into_iter().enumerate() {
        let z = (-a.abs()).exp(); let den = 1.+z;
        let t = d.t.v[i] != 0.;
        s.p.v[i] = (if a < 0. {z} else {1.})/den;
        s.g.v[i] = (if t {if a < 0. {1.} else {z}} else if a < 0. {-z} else {-1.})/den;
        s.w.v[i] = z.sqrt()/den;
        s.loss += (if t {-a} else {a}).max(0.) + z.ln_1p();
    }
    s
}
fn logit(d: &Data) -> (Mat, Mat) {
    let mut b = Mat::new(K,1);
    let mut v = state(d,&b);
    for _ in 0..=50 {
        let mut g = d.x.tmul(&v.g); let mut h = d.x.gram(&v.w);
        for j in 0..K { g.v[j] -= 0.5*b.v[j]; h.v[j*(K+1)] += 0.5; }
        let ch = chol(&h);
        let step = solve(&ch.trans(),&solve(&ch,&g,false),true);
        let delta = step.v.iter().fold(0.0_f64, |a, &x| a.max(x.abs()));
        let peak = b.v.iter().fold(0.0_f64, |a, &x| a.max(x.abs()));
        if dot(&step.v,&g.v) <= 1e-14*N as f64 && delta <= 1e-7*(1.+peak) { return (b,v.p); }
        let mut a = 1.; let mut ok = false;
        for _ in 0..40 {
            let mut cand = b.clone();
            for (c, &s) in cand.v.iter_mut().zip(&step.v) { *c += a*s; }
            let next = state(d,&cand);
            if next.loss <= v.loss + 8e-16*v.loss { b = cand; v = next; ok = true; break; }
            a *= 0.5;
        }
        assert!(ok, "line search failed");
    }
    panic!("IRLS did not converge")
}
fn aipw(d: &Data) -> i64 {
    let (b,p) = logit(d);
    let (mut mean,mut ss) = (0.,0.);
    for i in 0..N {
        let pi = p.v[i].clamp(0.01,0.99);
        let v = d.m1.v[i]-d.m0.v[i] + if d.t.v[i] != 0. {(d.y.v[i]-d.m1.v[i])/pi} else {(d.m0.v[i]-d.y.v[i])/(1.-pi)};
        let diff = v-mean; mean += diff/(i+1) as f64; ss += diff*(v-mean);
    }
    mix(mix(hash(19,&b,1e7),mean,1e7),(ss/(N-1) as f64/N as f64).sqrt(),1e9)
}
fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(),4);
    let (reps,warm): (usize,usize) = (args[2].parse().unwrap(),args[3].parse().unwrap());
    assert!(reps > 0);
    let run = match args[1].as_str() { "panel" => panel, "iv" => iv, "aipw" => aipw, _ => panic!("bad workload") };
    let d = fixture(&args[1]);
    for _ in 0..warm { std::hint::black_box(run(&d)); }
    let start = Instant::now(); let mut ck = 0;
    for _ in 0..reps { ck = std::hint::black_box(run(&d)); }
    println!("WORKLOAD {} MS {:.9} CHECKSUM {}",args[1],start.elapsed().as_secs_f64()*1000./reps as f64,ck);
}
