use std::time::Instant;

const OFFSET: u32 = 2166136261;
fn mix(z: u32, x: f64) -> u32 {
    (z ^ (x * 1_000_000.0).round() as i64 as u32).wrapping_mul(16777619)
}
fn packed(z: u32, x: &[f64]) -> u32 { x.iter().fold(z, |a, &b| mix(a, b)) }
fn normalize(x: &mut [f64], linear: bool) -> f64 {
    let peak = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let mut sum = 0.0;
    for v in x.iter_mut() {
        let q = (*v - peak).exp();
        sum += q;
        if linear { *v = q; }
    }
    let norm = sum.ln();
    for v in x { *v = if linear { *v / sum } else { (*v - peak) - norm }; }
    peak + norm
}
fn link(v: &[f64], a: &[f64], stride: usize) -> f64 {
    let mut peak = f64::NEG_INFINITY;
    for (i, &x) in v.iter().enumerate() { peak = peak.max(x + a[i * stride]); }
    if peak == f64::NEG_INFINITY { return peak; }
    let mut s = 0.0;
    for (i, &x) in v.iter().enumerate() { s += (x + a[i * stride] - peak).exp(); }
    peak + s.ln()
}
fn smooth(n: usize, k: usize, s: &[f64], a: &[f64], e: &[f64], g: &mut [f64], x: &mut [f64]) -> f64 {
    let (mut f, mut b, mut rhs) = (vec![0.; n*k], vec![0.; n*k], vec![0.; k]);
    let (mut total, mut err) = (0., 0.);
    for j in 0..k { f[j] = s[j] + e[j]; }
    for t in 0..n {
        let off = t*k;
        if t > 0 {
            for j in 0..k { f[off+j] = link(&f[off-k..off], &a[j..], k) + e[off+j]; }
        }
        let y = normalize(&mut f[off..off+k], false) - err;
        let next = total + y;
        err = (next - total) - y;
        total = next;
    }
    for t in (0..n-1).rev() {
        let off = t*k;
        for j in 0..k { rhs[j] = e[off+k+j] + b[off+k+j]; }
        for i in 0..k { b[off+i] = link(&rhs, &a[i*k..], 1); }
        normalize(&mut b[off..off+k], false);
    }
    for t in 0..n {
        let off = t*k;
        for i in 0..k { g[off+i] = f[off+i] + b[off+i]; }
        normalize(&mut g[off..off+k], true);
        if t+1 == n { continue; }
        for j in 0..k { rhs[j] = e[off+k+j] + b[off+k+j]; }
        let row = &mut x[off*k..off*k+k*k];
        for i in 0..k { for j in 0..k { row[i*k+j] = (f[off+i] + a[i*k+j]) + rhs[j]; } }
        normalize(row, true);
    }
    total
}
fn viterbi(n: usize, k: usize, a: &[f64], e: &[f64], path: &mut [usize]) -> f64 {
    let (mut x, mut y, mut prev) = (e[..k].to_vec(), vec![0.; k], vec![0; n*k]);
    for t in 1..n {
        for j in 0..k {
            let (mut peak, mut who) = (f64::NEG_INFINITY, 0);
            for i in 0..k {
                let v = x[i] + a[i*k+j];
                if v > peak { peak = v; who = i; }
            }
            y[j] = peak + e[t*k+j];
            prev[t*k+j] = who;
        }
        std::mem::swap(&mut x, &mut y);
    }
    let mut best = 0;
    for j in 1..k { if x[j] > x[best] { best = j; } }
    let val = x[best];
    for t in (0..n).rev() { path[t] = best; if t > 0 { best = prev[t*k+best]; } }
    val
}
fn stochastic(x: &mut [f64], d: usize) {
    for row in x.chunks_exact_mut(d) { let z: f64 = row.iter().sum(); for v in row { *v /= z; } }
}
fn hmm() -> u32 {
    const N: usize = 10_000; const K: usize = 16; const D: usize = 8;
    let ids: Vec<usize> = (0..N).map(|t| (5*t+t/13+t/41)%D).collect();
    let (mut pi, mut a, mut b, mut hist) = ([0.; K], [0.; K*K], [0.; K*D], [0.; 11]);
    let (mut e, mut g, mut x) = (vec![0.; N*K], vec![0.; N*K], vec![0.; (N-1)*K*K]);
    for i in 0..K {
        pi[i] = (1+(7*i+3)%17) as f64;
        for j in 0..K { a[i*K+j] = (1+(5*i+3*j+i*j)%17) as f64; }
        for j in 0..D { b[i*D+j] = (1+(5*i+7*j+i*j)%11) as f64; }
    }
    stochastic(&mut pi,K); stochastic(&mut a,K); stochastic(&mut b,D);
    for q in 0..=10 {
        let (lp, la, lb) = (pi.map(f64::ln), a.map(f64::ln), b.map(f64::ln));
        for t in 0..N { for j in 0..K { e[t*K+j] = lb[j*D+ids[t]]; } }
        hist[q] = smooth(N,K,&lp,&la,&e,&mut g,&mut x);
        assert!(q == 0 || hist[q] >= hist[q-1]);
        if q == 10 { break; }
        pi.copy_from_slice(&g[..K]); a.fill(0.); b.fill(0.);
        for row in x.chunks_exact(K*K) { for j in 0..K*K { a[j] += row[j]; } }
        for t in 0..N { for j in 0..K { b[j*D+ids[t]] += g[t*K+j]; } }
        stochastic(&mut pi,K); stochastic(&mut a,K); stochastic(&mut b,D);
    }
    packed(packed(packed(packed(OFFSET,&hist),&pi),&a),&b)
}
fn crf() -> u32 {
    const N: usize = 64; const K: usize = 12;
    let (s,mut a,mut e,mut g,mut x,mut path) = ([0.;K],[0.;K*K],[0.;N*K],[0.;N*K],[0.;(N-1)*K*K],[0;N]);
    let mut z = OFFSET;
    for i in 0..K { for j in 0..K { a[i*K+j] = (((7*i+5*j+i*j)%19) as f64-9.)/17.; } }
    for q in 0..200 {
        for t in 0..N { for j in 0..K { e[t*K+j] = (((7*q+3*t+13*j)%29) as f64-14.)/13.; } }
        z = mix(z,smooth(N,K,&s,&a,&e,&mut g,&mut x));
        z = mix(z,viterbi(N,K,&a,&e,&mut path));
        z = mix(z,g[q*53%(N*K)]);
        z = mix(z,x[q*137%((N-1)*K*K)]);
        for &j in &path { z = mix(z,j as f64); }
    }
    z
}
const V: usize = 256;
const A: usize = 1216;
#[derive(Clone, Copy, Default)]
struct Arc { v: usize, sib: Option<usize>, h: f64 }
struct Grid { arcs: Vec<Arc>, adj: [[usize;5];V], degree: [usize;V] }
impl Grid {
    fn add(&mut self, v: usize, sib: Option<usize>, h: f64) {
        self.adj[v][self.degree[v]] = self.arcs.len(); self.degree[v] += 1;
        self.arcs.push(Arc{v,sib,h});
    }
    fn variable(&self, fv: &[f64], v: usize, skip: usize) -> [f64;2] {
        let mut row = [0.;2];
        for &q in self.adj[v][..self.degree[v]].iter().rev() {
            if q != skip { row[0] += fv[2*q]; row[1] += fv[2*q+1]; }
        }
        row
    }
}
fn ladd(a: f64, b: f64) -> f64 { a.max(b) + (a.min(b) - a.max(b)).exp().ln_1p() }
fn damp(mut row: [f64;2], old: &mut [f64]) {
    normalize(&mut row,false);
    for j in 0..2 { old[j] = ladd(0.35f64.ln()+old[j], 0.65f64.ln()+row[j]); }
}
fn ising() -> u32 {
    let mut g = Grid { arcs: Vec::with_capacity(A), adj: [[0;5];V], degree: [0;V] };
    for i in 0..V {
        let h = (((7*i)%19) as f64-9.)/90.; let j = (12+i%5) as f64/50.;
        g.add(i, None, h);
        if i%16 != 15 { let q=g.arcs.len(); g.add(i,Some(q+1),j); g.add(i+1,Some(q),j); }
        if i<240 { let q=g.arcs.len(); g.add(i,Some(q+1),j); g.add(i+16,Some(q),j); }
    }
    let (mut fv,mut vf)=([-2f64.ln();2*A],[-2f64.ln();2*A]);
    for _ in 0..25 {
        for (i,a) in g.arcs.iter().enumerate() { damp(g.variable(&fv,a.v,i),&mut vf[2*i..]); }
        for (i,a) in g.arcs.iter().enumerate() {
            let h=a.h;
            let row=match a.sib {
                Some(j)=>[ladd(h+vf[2*j],-h+vf[2*j+1]),ladd(-h+vf[2*j],h+vf[2*j+1])],
                None=>[h,-h],
            };
            damp(row,&mut fv[2*i..]);
        }
    }
    let mut z=OFFSET;
    for i in 0..V { let mut row=g.variable(&fv,i,A); normalize(&mut row,true); z=packed(z,&row); }
    z
}
fn main() {
    let a=Instant::now(); let h=hmm(); let b=Instant::now(); let c=crf();
    let d=Instant::now(); let i=ising(); let e=Instant::now();
    println!("{} {} {} {h} {c} {i}", (b-a).as_nanos(), (d-b).as_nanos(), (e-d).as_nanos());
}
