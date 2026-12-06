// Rust reference: bracketed zeros, simultaneous Aberth, and nodal collocation.
use std::f64::consts::PI;
use std::ops::{Add, Div, Mul, Sub};

fn bin(x: f64) -> i64 { (x*1e8).round() as i64 }
fn f(x: f64) -> f64 { (100.*x).sin() + 0.3 * (37.*x).cos() - 0.1*x }

fn real_roots() -> i64 {
    let (mut a, mut v) = (-1., f(-1.));
    let (mut n, mut total) = (0, 0);
    for i in 1..=512 {
        let b = i as f64 / 256. - 1.;
        let w = f(b);
        if (v < 0.) != (w < 0.) {
            let (mut lo, mut hi) = (a,b);
            for _ in 0..48 {
                let m = (lo+hi)*0.5;
                if (f(m) < 0.) == (v < 0.) { lo = m; } else { hi = m; }
            }
            n += 1;
            total += n*bin((lo+hi)*0.5);
        }
        (a,v) = (b,w);
    }
    assert_eq!(n,63);
    total
}

#[derive(Clone, Copy)]
struct Z(f64, f64);
impl Add for Z {
    type Output = Z;
    fn add(self, w: Z) -> Z { Z(self.0+w.0, self.1+w.1) }
}
impl Sub for Z {
    type Output = Z;
    fn sub(self, w: Z) -> Z { Z(self.0-w.0, self.1-w.1) }
}
impl Mul for Z {
    type Output = Z;
    fn mul(self, w: Z) -> Z { Z(self.0*w.0-self.1*w.1, self.0*w.1+self.1*w.0) }
}
impl Div for Z {
    type Output = Z;
    fn div(self, w: Z) -> Z {
        let d = 1./(w.0*w.0+w.1*w.1);
        Z((self.0*w.0+self.1*w.1)*d, (self.1*w.0-self.0*w.1)*d)
    }
}
impl Z {
    fn abs(self) -> f64 { (self.0*self.0+self.1*self.1).sqrt() }
}

fn complex_roots() -> i64 {
    const N: usize = 64;
    let zero = Z(0.,0.);
    let one = Z(1.,0.);
    let mut c = [zero; N+1];
    c[0] = Z(-0.8,-0.3);
    c[17] = Z(0.05,0.04);
    c[N] = one;
    let rho = c[0].abs().powf(1./N as f64);
    let mut z: [Z; N] = std::array::from_fn(|j| {
        let (s,t) = (0.89 + 2.*PI*(j as f64)/(N as f64)).sin_cos();
        Z(rho*t,rho*s)
    });
    for _ in 0..40 {
        let mut max = 0.0_f64;
        z = std::array::from_fn(|j| {
            let x = z[j];
            let (mut p, mut d, mut s) = (one,zero,zero);
            for a in c[..N].iter().rev() { (d,p) = (d*x+p,p*x+*a); }
            for (i,&w) in z.iter().enumerate() { if i != j { s = s + one/(x-w); } }
            let delta = p/(d-p*s);
            max = max.max(delta.abs());
            x-delta
        });
        if max < 2e-15 { break; }
    }
    z.sort_unstable_by(|a,b| a.0.total_cmp(&b.0).then_with(||a.1.total_cmp(&b.1)));
    z.iter().enumerate().map(|(j,&x)| {
        assert!(c[..N].iter().rev().fold(one, |p,a| p*x+*a).abs() < 1e-12);
        (j as i64 + 1)*(2*bin(x.0)+3*bin(x.1))
    }).sum()
}

fn bvp() -> i64 {
    const N: usize = 96;
    const M: usize = N+1;
    let x: [f64;M] = std::array::from_fn(|i| (PI*(i as f64)/(N as f64)).cos());
    let sign: [f64;M] = std::array::from_fn(|i| {
        (if i == 0 || i == N { 2. } else { 1. }) * (if i%2 == 0 { 1. } else { -1. })
    });
    let mut d = [[0.0;M];M];
    let mut a = [[0.0;M+1];M];
    for i in 0..M { for j in 0..M { if i != j {
        d[i][j] = sign[i]/sign[j]/(x[i]-x[j]);
        d[i][i] -= d[i][j];
    } } }
    a[0][0] = 1.; a[N][N] = 1.; a[0][M] = 1_f64.exp(); a[N][M] = (-1_f64).exp();
    for i in 1..N {
        let v = x[i];
        let mut acc = 0.;
        for j in 0..M { if i != j {
            let d2 = 2.*d[i][j]*(d[i][i]-1./(v-x[j]));
            acc -= d2;
            a[i][j] = (1.+v*v)*d2+2.*v*d[i][j];
        } }
        a[i][i] = (1.+v*v)*acc + 2.*v*d[i][i]-1.;
        a[i][M] = (v*v+2.*v)*v.exp();
    }
    for k in 0..M {
        let mut p = k;
        for i in k+1..M { if a[i][k].abs() > a[p][k].abs() { p = i; } }
        a.swap(k,p);
        let row = a[k];
        for dst in &mut a[k+1..] {
            let s = dst[k]/row[k];
            for j in k+1..=M { dst[j] -= s*row[j]; }
        }
    }
    let mut u = [0.;M];
    let mut total = 0;
    for i in (0..M).rev() {
        let mut s = a[i][M];
        for j in i+1..M { s -= a[i][j]*u[j]; }
        u[i] = s/a[i][i];
        assert!((u[i]-x[i].exp()).abs() < 1e-8);
        total += (i as i64+1)*bin(u[i]);
    }
    total
}

fn main() {
    let (solve,reps): (fn()->i64, usize) = match std::env::args().nth(1).as_deref() {
        Some("real") => (real_roots,10),
        Some("complex") => (complex_roots,50),
        Some("bvp") => (bvp,50),
        _ => std::process::exit(2),
    };
    println!("CHECK {}", (0..reps).map(|_|solve()).sum::<i64>());
}
