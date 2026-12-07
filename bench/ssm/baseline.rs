use std::time::Instant;

type Mat = [f64; 64];
const ZERO: Mat = [0.0; 64];

#[derive(Clone, Copy)]
struct Model { n: usize, f: Mat, h: Mat, q: Mat, r: Mat, p0: Mat }
struct Filter { ll: f64, tape: Vec<f64>, a: Mat, p: Mat }
struct Smooth { ll: f64, means: Vec<f64>, covs: Vec<f64>, lags: Vec<f64> }

fn eye(n: usize, v: f64) -> Mat {
    let mut a = ZERO;
    for i in 0..n { a[i*n+i] = v; }
    a
}
fn trans(a: Mat, m: usize, n: usize) -> Mat {
    let mut b = ZERO;
    for i in 0..m { for j in 0..n { b[j*m+i] = a[i*n+j]; } }
    b
}
fn lin(mut a: Mat, b: Mat, n: usize, x: f64) -> Mat {
    for i in 0..n { a[i] += x*b[i]; }
    a
}
fn scale(mut a: Mat, n: usize, x: f64) -> Mat {
    for v in &mut a[..n] { *v *= x; }
    a
}
fn mm(a: Mat, b: Mat, m: usize, k: usize, n: usize) -> Mat {
    let mut c = ZERO;
    for i in 0..m { for j in 0..n {
        let mut s = 0.; for h in 0..k { s += a[i*k+h]*b[h*n+j]; }
        c[i*n+j] = s;
    }}
    c
}
fn sym(mut a: Mat, n: usize) -> Mat {
    for i in 0..n { for j in 0..i {
        let (x,y)=(a[i*n+j],a[j*n+i]); let v=if x==y {x} else {0.5*x+0.5*y};
        a[i*n+j]=v; a[j*n+i]=v;
    }}
    a
}
fn congr(a: Mat,b: Mat,m: usize,n: usize) -> Mat { mm(mm(a,b,m,n,n),trans(a,m,n),m,n,m) }
fn quad(a: Mat,b: Mat,m: usize,n: usize) -> Mat { mm(trans(a,m,n),mm(b,a,m,m,n),n,m,n) }
fn chol(a: Mat,n: usize) -> Mat {
    let (mut l,mut d)=(ZERO,[0.0;8]);
    for i in 0..n { d[i]=a[i*n+i].sqrt(); }
    for i in 0..n { for j in 0..=i {
        let mut s=0.; for k in 0..j { s+=l[i*n+k]*l[j*n+k]; }
        l[i*n+j]=if i==j {(1.-s).sqrt()} else {(a[i*n+j]/d[i].max(d[j])/d[i].min(d[j])-s)/l[j*n+j]};
    }}
    for i in 0..n { for j in 0..=i { l[i*n+j]*=d[i]; } }
    l
}
fn solve(l: Mat,y: Mat,n: usize,k: usize) -> Mat {
    let mut x=ZERO;
    for c in 0..k {
        for i in 0..n {
            let mut s=0.; for j in 0..i {s+=l[i*n+j]*x[j*k+c];} x[i*k+c]=(y[i*k+c]-s)/l[i*n+i];
        }
        for i in (0..n).rev() {
            let mut s=0.; for j in (i+1)..n {s+=l[j*n+i]*x[j*k+c];} x[i*k+c]=(x[i*k+c]-s)/l[i*n+i];
        }
    }
    x
}
fn model(n: usize) -> Model {
    let (mut f,mut h)=(ZERO,ZERO);
    for i in 0..n { for j in 0..n { f[i*n+j]=if i==j {0.6875-i as f64/64.} else {(((i*3+j*5)%7) as f64-3.)/128.}; } }
    for i in 0..4 { for j in 0..n { h[i*n+j]=if i==j {1.} else {(((i*5+j*3)%9) as f64-4.)/16.}; } }
    Model { n,f,h,q:eye(n,0.125),r:eye(4,0.375),p0:eye(n,0.5) }
}
fn width(n: usize) -> usize { 7*n+4*n*n+20 }
fn take(v: &[f64]) -> Mat { let mut m=ZERO; m[..v.len()].copy_from_slice(v); m }
fn store(dst: &mut [f64],off: &mut usize,x: Mat,n: usize) {
    dst[*off..*off+n].copy_from_slice(&x[..n]); *off+=n;
}
fn filter(m: Model,y: &[f64],t: usize) -> Filter {
    let (n,p)=(m.n,4); let nn=n*n;
    let (mut ll,mut off,mut a,mut v)=(0.,0,ZERO,m.p0); let mut tape=vec![0.;t*width(n)]; let ht=trans(m.h,p,n);
    for i in 0..t {
        let e=lin(take(&y[i*p..(i+1)*p]),mm(m.h,a,p,n,1),p,-1.);
        let ph=mm(v,ht,n,n,p); let innovation=sym(lin(congr(m.h,v,p,n),m.r,p*p,1.),p);
        for row in 0..p {
            let mut floor=1e-14*m.r[row*p+row];
            for j in 0..n {
                let z=m.h[row*n+j]*(1e-7*v[j*n+j].max(0.0).sqrt());
                floor+=z*z;
            }
            assert!(innovation[row*p+row]>floor);
        }
        let root=chol(innovation,p);
        let gain=trans(solve(root,trans(ph,n,p),p,n),p,n);
        let (alpha,w)=(solve(root,e,p,1),solve(root,eye(p,1.),p,p));
        let (g,u)=(mm(ht,alpha,n,p,1),mm(ht,solve(root,m.h,p,n),n,p,n));
        let a0=lin(eye(n,1.),mm(gain,m.h,n,p,n),nn,-1.);
        let (l,b)=(mm(m.f,a0,n,n,n),lin(a,mm(gain,e,n,p,1),n,1.));
        let c=sym(lin(congr(a0,v,n,n),congr(gain,m.r,n,p),nn,1.),n);
        let (mut ld,mut z)=(0.,0.); for j in 0..p {ld+=root[j*p+j].ln();z+=e[j]*alpha[j];}
        ll-=0.5*(4.*1.8378770664093453+(2.*ld+z));
        for (x,k) in [(a,n),(v,nn),(b,n),(c,nn),(l,nn),(g,n),(u,nn),(gain,n*p),(w,p*p),(alpha,p)] {
            store(&mut tape,&mut off,x,k);
        }
        a=mm(m.f,b,n,n,1);v=sym(lin(congr(m.f,c,n,n),m.q,nn,1.),n);
    }
    Filter {ll,tape,a,p:v}
}
fn smooth(m: Model,y: &[f64],t: usize) -> Smooth {
    let z=filter(m,y,t); let n=m.n;let nn=n*n;
    let (mut means,mut covs,mut lags)=(vec![0.;t*n],vec![0.;t*nn],vec![0.;(t-1)*nn]);
    let (mut score,mut info,mut left)=(ZERO,ZERO,eye(n,1.));
    for i in (0..t).rev() {
        let mut off=i*width(n)+n;
        let mut get=|k| {let x=take(&z.tape[off..off+k]);off+=k;x};
        let (p,b,v,l,g,u)=(get(nn),get(n),get(nn),get(nn),get(n),get(nn));
        let (r0,n0)=(lin(g,mm(trans(l,n,n),score,n,n,1),n,1.),sym(lin(u,quad(l,info,n,n),nn,1.),n));
        let fv=mm(m.f,v,n,n,n); let (mut a,mut c)=(b,v);
        if i<t-1 {
            a=lin(b,mm(trans(fv,n,n),score,n,n,1),n,1.);c=sym(lin(v,quad(fv,info,n,n),nn,-1.),n);
            lags[i*nn..(i+1)*nn].copy_from_slice(&mm(left,fv,n,n,n)[..nn]);
        }
        means[i*n..(i+1)*n].copy_from_slice(&a[..n]); covs[i*nn..(i+1)*nn].copy_from_slice(&c[..nn]);
        score=r0;info=n0;left=lin(eye(n,1.),mm(p,n0,n,n,n),nn,-1.);
    }
    Smooth {ll:z.ll,means,covs,lags}
}
fn mstep(mut m: Model,z: &Smooth,y: &[f64],t: usize) -> Model {
    let (n,p)=(m.n,4); let nn=n*n;
    let (mut q,mut r,mut old,mut oldv)=(ZERO,ZERO,ZERO,ZERO);
    for i in 0..t {
        let x=take(&z.means[i*n..(i+1)*n]); let v=take(&z.covs[i*nn..(i+1)*nn]); let yi=take(&y[i*p..(i+1)*p]);
        if i>0 {
            let e=lin(x,mm(m.f,old,n,n,1),n,-1.);
            let lf=mm(take(&z.lags[(i-1)*nn..i*nn]),trans(m.f,n,n),n,n,n);
            let cp=lin(lin(v,congr(m.f,oldv,n,n),nn,1.),lin(lf,trans(lf,n,n),nn,1.),nn,-1.);
            q=lin(q,lin(cp,mm(e,e,n,1,n),nn,1.),nn,1.);
        }
        let ey=lin(yi,mm(m.h,x,p,n,1),p,-1.);
        r=lin(r,lin(congr(m.h,v,p,n),mm(ey,ey,p,1,p),p*p,1.),p*p,1.);
        old=x; oldv=v;
    }
    m.q=sym(scale(q,nn,1./(t-1) as f64),n);m.r=sym(scale(r,p*p,1./t as f64),p);m
}
fn check(v: f64,h: i64) -> i64 { (h*65599+(v*1e6).round() as i64)&2147483647 }
fn fold(a: &[f64],h: i64) -> i64 {
    let (mut s,mut v)=(0.,0.); for (i,x) in a.iter().enumerate() {s+=x;v+=x*(1+i%13) as f64;}
    check(v,check(s,h))
}
fn work(mode: &str,mut m: Model,y: &[f64],t: usize) -> i64 {
    let n=m.n;
    if mode=="filter" {let z=filter(m,y,t);return fold(&z.p[..n*n],fold(&z.a[..n],fold(&z.tape,check(z.ll,0))));}
    let mut z=smooth(m,y,t);
    if mode=="smooth" {return fold(&z.lags,fold(&z.covs,fold(&z.means,check(z.ll,0))));}
    let mut h=[0.0;26]; h[0]=z.ll;
    for val in &mut h[1..] { m=mstep(m,&z,y,t);let w=smooth(m,y,t);assert!(w.ll>=z.ll);z=w;*val=z.ll; }
    fold(&m.r[..16],fold(&m.q[..n*n],fold(&h,n as i64)))
}
fn main() {
    let mode=std::env::args().nth(1).unwrap_or_default();
    if !matches!(mode.as_str(),"filter"|"smooth"|"em") {std::process::exit(2);}
    let (n,t)=if mode=="em" {(6,2000)} else {(8,10000)};let mut y=vec![0.;t*4];let m=model(n);
    for i in 0..t { for c in 0..4 {y[4*i+c]=(((i*(11+c)+c*17)%113) as f64-56.)/64.+(((i*(19+c*2)+c*11)%67) as f64-33.)/128.;} }
    let warm=work(&mode,m,&y,t);let start=Instant::now();let h=work(&mode,m,&y,t);let ms=start.elapsed().as_secs_f64()*1000.;
    assert_eq!(h,warm);println!("CHECK {h} {ms:.8}");
}
