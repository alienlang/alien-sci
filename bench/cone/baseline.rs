// Dense cone projection ADMM reference (the same equations as baseline.c).
use std::fmt::Write;
use std::{env, fs, time::Instant};

struct Problem {
    n: usize,
    m: usize,
    ne: usize,
    nl: usize,
    repeats: usize,
    soc: Vec<usize>,
    p: Vec<f64>,
    q: Vec<f64>,
    a: Vec<f64>,
    b: Vec<f64>,
}

fn fixture(path: &str) -> Problem {
    let text = fs::read_to_string(path).unwrap();
    let mut t = text.split_whitespace();
    let mut uint = || t.next().unwrap().parse::<usize>().unwrap();
    let (n, m, ne, nl, nc, repeats) = (uint(), uint(), uint(), uint(), uint(), uint());
    assert!((1..=64).contains(&n) && (1..=832).contains(&m) && (1..=20).contains(&repeats));
    assert!(ne <= m && nl <= m - ne && nc <= m / 2);
    let soc: Vec<_> = (0..nc).map(|_| uint()).collect();
    let mut left = m - ne - nl;
    for &w in &soc {
        assert!(w >= 2 && w <= left);
        left -= w;
    }
    assert_eq!(left, 0);
    let mut read = |k| -> Vec<f64> {
        (0..k)
            .map(|_| {
                let v = t.next().unwrap().parse::<f64>().unwrap();
                assert!(v.is_finite());
                v
            })
            .collect()
    };
    Problem { n, m, ne, nl, repeats, soc, p: read(n * n), q: read(n), a: read(m * n), b: read(m) }
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn project(p: &Problem, s: &mut [f64]) {
    s[..p.ne].fill(0.0);
    let mut off = p.ne + p.nl;
    for v in &mut s[p.ne..off] { *v = v.max(0.0); }
    for &w in &p.soc {
        let v = &mut s[off..off + w];
        let d = dot(&v[1..], &v[1..]).sqrt();
        let h = v[0];
        if d <= -h {
            v.fill(0.0);
        } else if d > h {
            v[0] = 0.5 * (d + h);
            let frac = v[0] / d;
            for z in &mut v[1..] { *z *= frac; }
        }
        off += w;
    }
}

fn factor(p: &Problem) -> Vec<f64> {
    let n = p.n;
    let mut l = vec![0.0; n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut v = p.p[i * n + j] + if i == j { 1e-8 } else { 0.0 };
            for a in p.a.chunks_exact(n) { v += a[i] * a[j]; }
            v -= dot(&l[i * n..i * n + j], &l[j * n..j * n + j]);
            l[i * n + j] = if i == j {
                assert!(v.is_finite() && v > 0.0);
                v.sqrt()
            } else {
                v / l[j * n + j]
            };
        }
    }
    l
}

fn triangular(l: &[f64], x: &mut [f64]) {
    let n = x.len();
    for i in 0..n { x[i] = (x[i] - dot(&l[i * n..i * n + i], &x[..i])) / l[i * n + i]; }
    for i in (0..n).rev() {
        let mut v = x[i];
        for j in i + 1..n { v -= l[j * n + i] * x[j]; }
        x[i] = v / l[i * n + i];
    }
}

fn kkt(p: &Problem, x: &[f64], s: &[f64], z: &[f64], ax: &[f64]) -> Option<f64> {
    let within = |x: f64| x.abs() <= 2e-10;
    if !(0..p.m).all(|i| within(ax[i] + s[i] - p.b[i])) { return None; }
    let mut xpx = 0.0;
    for (j, prow) in p.p.chunks_exact(p.n).enumerate() {
        let px = dot(prow, x);
        xpx += x[j] * px;
        let mut d = px + p.q[j];
        for (a, zi) in p.a.chunks_exact(p.n).zip(z) { d += a[j] * zi; }
        if !within(d) { return None; }
    }
    let qx = dot(&p.q, x);
    (within(xpx + qx + dot(&p.b, z)) && within(dot(s, z))).then_some(0.5 * xpx + qx)
}

fn solve(p: &Problem) -> (f64, Vec<f64>) {
    let (n, m) = (p.n, p.m);
    let l = factor(p);
    let (mut x, mut s, mut z, mut ax, mut t) = (vec![0.0; n], vec![0.0; m], vec![0.0; m], vec![0.0; m], vec![0.0; m]);
    for it in 1..=20000 {
        for i in 0..m { t[i] = p.b[i] - s[i] - z[i]; }
        for j in 0..n { x[j] = 1e-8 * x[j] - p.q[j]; }
        for (a, ti) in p.a.chunks_exact(n).zip(&t) {
            for (xj, aij) in x.iter_mut().zip(a) { *xj += aij * ti; }
        }
        triangular(&l, &mut x);
        for i in 0..m {
            ax[i] = dot(&p.a[i * n..(i + 1) * n], &x);
            t[i] = 1.6 * ax[i] - 0.6 * (p.b[i] - s[i]) - p.b[i] + z[i];
            s[i] = -t[i];
        }
        project(p, &mut s);
        for i in 0..m { z[i] = t[i] + s[i]; }
        if it % 5 == 0 {
            if let Some(obj) = kkt(p, &x, &s, &z, &ax) { return (obj, x); }
        }
    }
    panic!("ADMM did not meet the KKT tolerance");
}

fn fingerprint((obj, x): &(f64, Vec<f64>)) -> String {
    let q = |v: f64| (v * 1e7).round() as i64;
    let mut s = q(*obj).to_string();
    for v in x { write!(&mut s, ":{}", q(*v)).unwrap(); }
    s
}

fn main() {
    let p = fixture(&env::args().nth(1).unwrap());
    solve(&p);
    let t = Instant::now();
    let results: Vec<_> = (0..p.repeats).map(|_| solve(&p)).collect();
    let ms = t.elapsed().as_secs_f64() * 1e3;
    let key = fingerprint(&results[0]);
    assert!(results.iter().all(|r| fingerprint(r) == key));
    println!("{ms:.9} {key}");
}
