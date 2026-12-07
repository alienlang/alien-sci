// Matched binary64 algorithms; native libm is used only by this benchmark arm.
use std::{env, time::Instant};

#[link(name = "m")]
extern "C" {
    fn erfc(x: f64) -> f64;
}
fn add(x: f64, s: &mut f64, e: &mut f64) {
    let y = x - *e;
    let t = *s + y;
    *e = (t - *s) - y;
    *s = t;
}
fn step(i: usize, a: f64, b: f64) -> f64 {
    let u = a * b;
    u / (i as f64 + u)
}
fn blocking(c: usize, a: f64) -> f64 { (1..=c).fold(1., |b, i| step(i, a, b)) }
fn delay(c: usize, a: f64, b: f64) -> f64 { c as f64 * b / ((c as f64 - a) + a * b) }
fn staff(a: f64) -> usize {
    let mut b = 1.;
    for i in 1..=201 {
        b = step(i, a, b);
        if (i as f64) > a && 1. - delay(i, a, b) >= 0.8 { return i; }
    }
    panic!("staff budget exhausted")
}
fn markov(i: usize, pi: &mut [f64]) -> f64 {
    let c = 1 + i % 200;
    let k = c + 1 + i % 27;
    let a = (c as f64 - 0.25) * 0.75;
    let lam = c as f64 * (0.4 + (i % 7) as f64 * 0.27);
    let mu = 1.25;
    let pi = &mut pi[..=k];
    pi.fill(0.);
    let (mut lo, mut hi) = (0, k);
    while lo < hi {
        let mid = (lo + hi) / 2;
        if lam > mu * c.min(mid + 1) as f64 { lo = mid + 1; } else { hi = mid; }
    }
    pi[lo] = 1.;
    for j in (1..=lo).rev() {
        if pi[j] == 0. { break; }
        pi[j - 1] = pi[j] * (mu * c.min(j) as f64 / lam);
    }
    for j in lo..k {
        if pi[j] == 0. { break; }
        pi[j + 1] = pi[j] * (lam / (mu * c.min(j + 1) as f64));
    }
    let (mut z, mut ez, mut l, mut el, mut lq, mut eq, mut b, mut eb, mut t, mut et) = (0.,0.,0.,0.,0.,0.,0.,0.,0.,0.);
    for &p in pi.iter() { add(p, &mut z, &mut ez); }
    for (j, p) in pi.iter_mut().enumerate() {
        *p /= z;
        add(j as f64 * *p, &mut l, &mut el);
        if j < c { add(j as f64 * *p, &mut b, &mut eb); }
        else { add((j - c) as f64 * *p, &mut lq, &mut eq); add(*p, &mut t, &mut et); }
    }
    let x = mu * (b + c as f64 * t);
    blocking(c,a*0.875) + delay(c,a,blocking(c,a)) + staff(a) as f64 + pi[k] + l + lq + l/x + lq/x + x
}
fn network(i: usize) -> f64 {
    let (mut s, mut d, mut q, mut r) = ([0.;16],[0.;16],[0.;16],[0.;16]);
    let (mut scale, mut x) = (0.0_f64, 0.);
    for j in 0..16 {
        s[j] = 0.6 + ((i*17+j*13)%64) as f64 / 64.;
        d[j] = s[j] * (1. + (j%3) as f64*0.25);
        scale = scale.max(d[j]);
    }
    for di in &mut d { *di /= scale; }
    for pop in 1..=200 {
        let (mut total,mut e) = (0.,0.);
        for j in 0..16 { add(d[j] * if j%5==0 {1.} else {1.+q[j]}, &mut total, &mut e); }
        x = pop as f64/total;
        for j in 0..16 {
            let f = if j%5==0 {1.} else {1.+q[j]};
            if pop==200 { r[j]=s[j]*f; }
            q[j]=x*(d[j]*f);
        }
    }
    x/scale+q[i%16]+r[i%16]
}
fn mass(v: &mut [f64], s: f64) {
    for j in (1..18).rev() { v[j] = s*v[j] + (1.-s)*v[j-1]; }
    v[0] *= s;
}
fn reliability(i: usize, tab: &mut [f64], v: &mut [f64], p: &mut [f64]) -> f64 {
    tab[..18].fill(0.);
    tab[0]=1.;
    for (j,pj) in p.iter_mut().enumerate() {
        *pj = 0.5 + ((i*13+j*17)%32) as f64/64.;
        tab.copy_within(18*j..18*(j+1),18*(j+1));
        mass(&mut tab[18*(j+1)..18*(j+2)],*pj);
    }
    v.fill(0.); v[0]=1.;
    for &s in p.iter() { mass(v,s); }
    let mut a: f64 = v.iter().sum();
    v.fill(0.); v[0]=1.;
    for j in (0..48).rev() {
        let b: f64 = (0..18).map(|h| tab[18*j+h]*v[17-h]).sum();
        a += (j+1) as f64*b;
        mass(v,p[j]);
    }
    a
}
fn survival(z: f64) -> f64 {
    // SAFETY: erfc accepts every binary64 argument and has no pointer or lifetime preconditions.
    0.5 * unsafe { erfc(z * std::f64::consts::FRAC_1_SQRT_2) }
}
fn loss(z: f64, p: f64) -> f64 {
    if z>40. { return 0.; }
    if z< -40. { return -z; }
    let pdf=0.3989422804014327*(-0.5*z*z).exp();
    if z<8. { return pdf-z*p; }
    let u=(1..=32).rev().fold(0.,|u,i| i as f64/(z+u));
    pdf*(u/(z+u))
}
fn inventory(i: usize) -> f64 {
    let (d,order,h,p)=((800+i%600) as f64,(25+i%31) as f64,2.+(i%4) as f64*0.25,(12+i%13) as f64);
    let (mean,sig)=((100+i%40) as f64,12.+(i%19) as f64*0.5);
    let c=(p/h)*d;
    let b=2.*(sig/c);
    let (sa,sb)=((((2.*order)*h)/d).sqrt()/p,b.sqrt());
    let (mut lo,mut hi,mut z)=(-(2.*(0.7978845608028654_f64.ln()-b.ln())).sqrt(),40.,0.);
    for n in 0..=64 {
        z=0.5*(lo+hi);
        if z==lo || z==hi || n==64 { break; }
        let t=survival(z);
        let term=sb*loss(z,t).max(0.).sqrt();
        let top=sa.max(term);
        let ratio=sa.min(term)/top;
        if t>top*(1.+ratio*ratio).sqrt() { lo=z; } else { hi=z; }
    }
    let t=survival(z);
    let shortage=sig*loss(z,t);
    ((2.*d/h)*(order+p*shortage)).sqrt()+(mean+sig*z)+shortage+t
}
fn main() {
    let workload=env::args().nth(1).expect("workload");
    let start=Instant::now();
    let mut sum=0.;
    match &workload[..] {
        "markov" => { let mut pi=[0.;228]; for i in 0..10000 { sum+=markov(i,&mut pi); } }
        "network" => { for i in 0..200 { sum+=network(i); } }
        "design" => {
            let (mut tab,mut v,mut p)=([0.;49*18],[0.;18],[0.;48]);
            for i in 0..2000 { sum+=reliability(i,&mut tab,&mut v,&mut p); }
            for i in 0..10000 { sum+=inventory(i); }
        }
        _ => panic!("unknown workload"),
    }
    println!("CHECK {} {}", (sum*10000.+0.5) as i64, start.elapsed().as_nanos());
}
