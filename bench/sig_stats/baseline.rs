//! Scalar Rust comparison using fixed-size stack arrays and the same fixture/working sizes as C.
use std::{env, time::Instant};

const N: usize = 65536;
const S: usize = 1024;
const K: usize = 7;
const P: usize = 32;
const M: usize = 8192;
const C: usize = 8;
const PI: f64 = std::f64::consts::PI;

fn uniform(r: &mut u32) -> f64 {
    *r = r.wrapping_mul(1664525).wrapping_add(1013904223);
    (*r >> 16) as f64 / 32768.0 - 1.0
}
fn fixture(x: &mut [f64], mixed: bool) {
    let mut r = if mixed { 731128 } else { 141087 };
    if mixed {
        for row in x.chunks_exact_mut(C) {
            let mut a = [0.0; C];
            let mut sum = 0.0;
            for (j, y) in a.iter_mut().enumerate() {
                let u = uniform(&mut r);
                *y = match j & 3 {
                    0 => u,
                    1 => u * (u * u),
                    2 => if u < 0.1 { -0.9 } else { 1.1 },
                    _ => if u < -0.8 { -1.4 } else if u > 0.8 { 1.4 } else { 0.1 * u },
                };
                sum += *y;
            }
            for j in 0..C { row[j] = a[j] + (0.1 + 0.0078125 * j as f64) * sum; }
        }
    } else {
        for (i, y) in x.iter_mut().enumerate() { *y = uniform(&mut r) + if i & 63 < 32 { 0.5 } else { -0.5 }; }
    }
}
fn fold(h: u32, x: f64, s: f64) -> u32 {
    assert!(x.is_finite());
    h.wrapping_mul(1664525) ^ ((x * s).round() as i64 as u32)
}
fn hash(h: u32, x: &[f64], s: f64) -> u32 { x.iter().fold(h, |a, &v| fold(a, v, s)) }
fn dot(x: &[f64], y: &[f64]) -> f64 { x.iter().zip(y).fold(0.0, |s, (&a, &b)| s + a*b) }
fn maxabs(x: &[f64]) -> f64 { x.iter().fold(0.0_f64, |s, &u| s.max(u.abs())) }

fn twiddles(c: &mut [f64], s: &mut [f64]) {
    let n = (2 * c.len()) as f64;
    for i in 0..c.len() { let p = 2.0 * PI * i as f64 / n; c[i] = p.cos(); s[i] = p.sin(); }
}
fn fft(r: &mut [f64], u: &mut [f64], c: &[f64], s: &[f64], inv: bool) {
    let n = r.len();
    let mut j = 0;
    for i in 1..n {
        let mut b = n / 2;
        while j & b != 0 { j ^= b; b >>= 1; }
        j ^= b;
        if i < j { r.swap(i, j); u.swap(i, j); }
    }
    let mut k = 1;
    while k < n {
        for i in (0..n).step_by(2*k) { for j in 0..k {
            let (t, a, b) = (j*n/(2*k), i+j, i+j+k);
            let si = if inv { s[t] } else { -s[t] };
            let (re, im) = (c[t]*r[b]-si*u[b], c[t]*u[b]+si*r[b]);
            r[b] = r[a]-re; u[b] = u[a]-im; r[a] += re; u[a] += im;
        }}
        k *= 2;
    }
}
fn welch(x: &[f64], p: &mut [f64]) {
    let (mut w, mut r, mut u, mut c, mut s) = ([0.0;S], [0.0;S], [0.0;S], [0.0;S/2], [0.0;S/2]);
    let scale = maxabs(x);
    twiddles(&mut c, &mut s);
    for (i, v) in w.iter_mut().enumerate() { *v = 0.5 - 0.5*(2.0*PI*i as f64/S as f64).cos(); }
    let norm = (N/(S/2)-1) as f64 * dot(&w,&w);
    for k in (0..=N-S).step_by(S/2) {
        let mean = x[k..k+S].iter().fold(0.0, |a, v| a + v/scale) / S as f64;
        for j in 0..S { r[j]=w[j]*(x[k+j]/scale-mean);u[j]=0.0; }
        fft(&mut r,&mut u,&c,&s,false);
        for j in 0..=S/2 { p[j] += r[j]*r[j]+u[j]*u[j]; }
    }
    for (i, y) in p.iter_mut().enumerate() { *y = scale * ((*y * if i!=0 && i!=S/2 { 2.0 } else { 1.0 } / norm)*scale); }
}
fn bisect(d: &[f64], e: &[f64], rank: usize) -> f64 {
    let (mut lo, mut hi) = (-0.5, 0.5);
    for _ in 0..62 {
        let mid = (lo+hi)*0.5;
        if mid==lo || mid==hi { return mid; }
        let (mut q, mut count) = (1.0, 0);
        for j in 0..S {
            q = d[j]-mid-if j!=0 { e[j-1]*e[j-1]/q } else { 0.0 };
            if q.abs()<1e-100 { q = -1e-100; }
            if q<0.0 { count+=1; }
        }
        if count>rank { hi=mid; } else { lo=mid; }
    }
    (lo+hi)*0.5
}
fn dpss(ratios: &mut [f64]) {
    let (mut d,mut e,mut ker,mut v) = ([0.0;S],[0.0;S-1],[0.0;S],[[0.0;S];K]);
    for i in 0..S {
        let z = (S as f64-1.0-2.0*i as f64)/S as f64;
        let p = PI*i as f64;
        d[i]=(z*z)*(0.25*(8.0*PI/S as f64).cos());
        if i+1<S { e[i]=0.5*((i+1)*(S-1-i)) as f64/(S*S) as f64; }
        ker[i]=if i==0 { 8.0/S as f64 } else { 2.0*(p*(8.0/S as f64)).sin()/p };
    }
    for k in 0..K {
        let (past, tail) = v.split_at_mut(k);
        let x = &mut tail[0];
        let (mut ld, mut y) = ([0.0;S],[0.0;S]);
        let mu = bisect(&d,&e,S-1-k)+2e-15;
        for i in 0..S {
            let q=d[i]-mu-if i!=0 {e[i-1]*e[i-1]/ld[i-1]} else {0.0};
            ld[i]=if q.abs()<1e-30 {1e-30_f64.copysign(q)} else {q};
            x[i]=((i+1)*(k+257)%1009) as f64/504.0-1.0;
        }
        let sg = if k&1==0 { 1.0 } else { -1.0 };
        for _ in 0..5 {
            for i in 0..S {y[i]=x[i]-if i!=0 {e[i-1]*(y[i-1]/ld[i-1])} else {0.0};}
            for i in (0..S).rev() {x[i]=(y[i]-if i+1<S {e[i]*x[i+1]} else {0.0})/ld[i];}
            for i in 0..S/2 {let j=S-1-i;x[i]=0.5*(x[i]+sg*x[j]);x[j]=sg*x[i];}
            for _ in 0..2 { for j in (k&1..k).step_by(2) {
                let h=dot(x,&past[j]); for i in 0..S {x[i]-=h*past[j][i];}
            }}
            let a=1.0/dot(x,x).sqrt(); for y in x.iter_mut() {*y*=a;}
        }
        let (mut sum,mut c)=(0.0,0.0);
        for j in 0..S {let q=ker[j]*dot(&x[..S-j],&x[j..])-c;let a=sum+q;c=(a-sum)-q;sum=a;}
        ratios[k]=sum.min(0.9999999999999999);
    }
}
fn burg(x: &[f64], a: &mut [f64]) -> f64 {
    let (mut f,mut b,mut t)=([0.0;N],[0.0;N],[0.0;P]);
    let sc=maxabs(x);
    let mean=x.iter().fold(0.0,|s,&v|s+v/sc)/N as f64;
    for i in 0..N {f[i]=x[i]/sc-mean;b[i]=f[i];}
    let mut v=dot(&f,&f)/N as f64;
    for m in 0..P {
        let (mut cr,mut en)=(0.0,0.0);
        for i in m+1..N {cr+=f[i]*b[i-1];en+=f[i]*f[i]+b[i-1]*b[i-1];}
        let k=-2.0*cr/en;
        v=(v*(1.0-k))*(1.0+k);
        for i in 0..m {t[i]=a[i]+k*a[m-1-i];}
        a[..m].copy_from_slice(&t[..m]);a[m]=k;
        if m+1<P {for i in (m+1..N).rev() {let (q,z)=(f[i],b[i-1]);f[i]=q+k*z;b[i]=z+k*q;}}
    }
    sc*(v*sc)
}
fn envelope(x: &[f64], r: &mut [f64]) {
    let (mut u,mut c,mut s)=([0.0;N],[0.0;N/2],[0.0;N/2]);
    r.copy_from_slice(x);twiddles(&mut c,&mut s);fft(r,&mut u,&c,&s,false);
    for i in 1..N/2 {r[i]*=2.0;u[i]*=2.0;}
    for i in N/2+1..N {r[i]=0.0;u[i]=0.0;}
    fft(r,&mut u,&c,&s,true);
    for i in 0..N {r[i]=(r[i]/N as f64).hypot(u[i]/N as f64);}
}
fn jacobi(a: &mut [f64], v: &mut [f64], s: &mut [f64]) {
    v.fill(0.0);for i in 0..C {v[i*C+i]=1.0;}
    for _ in 0..60 {
        let mut changed=false;
        for i in 0..C {for j in i+1..C {
            let (mut aa,mut bb,mut ab)=(0.0,0.0,0.0);
            for row in a.chunks_exact(C) {let (x,y)=(row[i],row[j]);aa+=x*x;bb+=y*y;ab+=x*y;}
            if ab.abs()<=1e-15*(aa*bb).sqrt() {continue;}
            let tau=(bb-aa)/(2.0*ab);
            let t=(1.0/(tau.abs()+1.0_f64.hypot(tau))).copysign(tau);
            let c=1.0/(1.0+t*t).sqrt();let s0=t*c;
            for row in a.chunks_exact_mut(C).chain(v.chunks_exact_mut(C)) {
                let (x,y)=(row[i],row[j]);row[i]=c*x-s0*y;row[j]=s0*x+c*y;
            }
            changed=true;
        }}
        if !changed {break;}
    }
    for j in 0..C {s[j]=a.chunks_exact(C).fold(0.0,|z,r|z+r[j]*r[j]).sqrt();}
}
fn pca(x: &mut [f64], k: &mut [f64]) {
    let (mut v,mut s,mut mean)=([0.0;C*C],[0.0;C],[0.0;C]);
    let scale=maxabs(x);
    for row in x.chunks_exact(C) {for j in 0..C {mean[j]+=row[j]/scale;}}
    for m in &mut mean {*m/=M as f64;}
    for row in x.chunks_exact_mut(C) {for j in 0..C {row[j]=row[j]/scale-mean[j];}}
    jacobi(x,&mut v,&mut s);
    for j in 0..C {
        let mut p=j;for i in j+1..C {if s[i]>s[p] {p=i;}}
        s.swap(p,j);assert!(s[j]>0.0);
        let h=(M as f64).sqrt()/s[j];
        for row in x.chunks_exact_mut(C) {row.swap(p,j);row[j]*=h;}
        for (i,row) in v.chunks_exact_mut(C).enumerate() {row.swap(p,j);k[j*C+i]=(row[j]*h)/scale;}
    }
}
fn ica(z: &mut [f64], y: &mut [f64], u: &mut [f64]) {
    let (mut w,mut k,mut v,mut s)=([0.0;C*C],[0.0;C*C],[0.0;C*C],[0.0;C]);
    pca(z,&mut k);
    for i in 0..C {for j in 0..C {
        w[i*C+j]=if i==0 {(1.0/C as f64).sqrt()} else {(2.0/C as f64).sqrt()*(PI*i as f64*(j as f64+0.5)/C as f64).cos()};
    }}
    for _ in 0..25 {
        for i in 0..C {
            let mut h=[0.0;C];let mut d=0.0;
            for row in z.chunks_exact(C) {
                let g=dot(&w[i*C..(i+1)*C],row).tanh();d+=1.0-g*g;
                for j in 0..C {h[j]+=g*row[j];}
            }
            for j in 0..C {u[i*C+j]=h[j]/M as f64-(d/M as f64)*w[i*C+j];}
        }
        jacobi(u,&mut v,&mut s);
        for i in 0..C {for j in 0..C {
            let mut t=0.0;for q in 0..C {t+=(u[i*C+q]/s[q])*v[j*C+q];}w[i*C+j]=t;
        }}
    }
    for i in 0..C {for j in 0..C {
        let mut t=0.0;for q in 0..C {t+=w[i*C+q]*k[q*C+j];}u[i*C+j]=t;
    }}
    for (dst,row) in y.chunks_exact_mut(C).zip(z.chunks_exact(C)) {
        for (j,value) in dst.iter_mut().enumerate() {*value=dot(&w[j*C..(j+1)*C],row);}
    }
}
fn amari(g: &mut [f64]) -> f64 {
    for row in g.chunks_exact_mut(C) {
        let s=row.iter().enumerate().fold(0.0,|v,(j,x)|v+x*(0.1+0.0078125*j as f64));
        for x in row {*x=(*x+s).abs();}
    }
    let mut a=0.0;
    for i in 0..C {
        let row=&g[i*C..(i+1)*C];
        let rm=maxabs(row);let cm=g.chunks_exact(C).fold(0.0_f64,|m,r|m.max(r[i]));
        a+=(row.iter().fold(0.0,|s,x|s+x/rm)-1.0)+(g.chunks_exact(C).fold(0.0,|s,r|s+r[i]/cm)-1.0);
    }
    a/(2*C*(C-1)) as f64
}
fn main() {
    let kind=env::args().nth(1).expect("workload required");
    let (mut x,mut y)=([0.0;N],[0.0;N]);
    fixture(&mut x,kind=="ica");
    let (h,dt)=match kind.as_str() {
        "spectral"=>{
            let (mut d,mut p)=([0.0;K],[0.0;S/2+1]);let t=Instant::now();
            dpss(&mut d);welch(&x,&mut p);let dt=t.elapsed();
            (hash(hash(1,&d,1e6),&p,1e6),dt)
        },
        "ar"=>{
            let mut a=[0.0;P];let t=Instant::now();
            let v=burg(&x,&mut a);envelope(&x,&mut y);let dt=t.elapsed();
            (hash(hash(fold(1,v,1e6),&a,1e6),&y,1e5),dt)
        },
        "ica"=>{
            let mut u=[0.0;C*C];let t=Instant::now();
            ica(&mut x,&mut y,&mut u);let dt=t.elapsed();assert!(y[N-1].is_finite());
            (fold(1,amari(&mut u),1e5),dt)
        },
        _=>panic!("unknown workload"),
    };
    println!("CHECK {} {:.6}",h,dt.as_secs_f64()*1000.0);
}
