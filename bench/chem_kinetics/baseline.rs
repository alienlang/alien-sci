use std::time::Instant;

const ATOMS: [[i32; 8]; 4] = [[1,0,1,0,1,0,0,0], [0,2,0,2,4,0,0,3], [1,1,2,0,0,2,0,0], [0,0,0,0,0,0,2,1]];
const FEED: [f64; 8] = [1.0,0.5,0.0,0.0,0.25,0.2,0.5,0.0];
const G0: [f64; 8] = [-2.0,-3.0,-4.0,0.0,-2.8,-0.1,0.1,-1.2];
const LN_P0: f64 = 11.512925464970229;
const R: f64 = 8.31446261815324;

fn solve(n: usize, a: &mut [f64], b: &mut [f64]) {
    for k in 0..n {
        let mut p=k;
        for i in k+1..n { if a[i*n+k].abs()>a[p*n+k].abs() { p=i; } }
        assert!(a[p*n+k].is_finite() && a[p*n+k]!=0.0);
        for j in k..n { a.swap(k*n+j,p*n+j); }
        b.swap(p,k);
        for i in k+1..n {
            let m=a[i*n+k]/a[k*n+k];
            for j in k+1..n { a[i*n+j]-=m*a[k*n+j]; }
            b[i]-=m*b[k];
        }
    }
    for i in (0..n).rev() {
        for j in i+1..n { b[i]-=a[i*n+j]*b[j]; }
        b[i]/=a[i*n+i];
    }
}

fn residual(g: &[f64;8], b: &[f64;4], logp: f64, z: &[f64;12], x: &mut [f64;8], f: &mut [f64;12]) -> (f64,f64) {
    let mut s=0.0;
    for j in 0..8 {
        if !(z[j]>-690.0 && z[j]<30.0) { return (f64::INFINITY,0.0); }
        x[j]=z[j].exp(); s+=x[j];
    }
    let lp=logp-s.ln();
    for j in 0..8 {
        f[j]=g[j]+(z[j]+lp);
        for k in 0..4 { f[j]+=z[8+k]*f64::from(ATOMS[k][j]); }
    }
    for k in 0..4 {
        let mut v=0.0;
        for j in 0..8 { v+=f64::from(ATOMS[k][j])*x[j]; }
        f[8+k]=(v-b[k])/b[k];
    }
    let err=f.iter().fold(0.0_f64, |u,&v| if v.is_finite() { u.max(v.abs()) } else { f64::INFINITY });
    (err,s)
}

fn equilibrium(i: usize, out: &mut [f64]) {
    let total: f64=FEED.iter().sum();
    let (mut x,mut g,mut b,mut z,mut f,mut a)=([0.;8],[0.;8],[0.;4],[0.;12],[0.;12],[0.;144]);
    let t=(650+(13*i)%501) as f64;
    let logp=((90000+1000*(i%97)) as f64).ln()-LN_P0;
    for j in 0..8 {
        let y=FEED[j]/total;
        z[j]=y.max(0.125/8.0).ln(); g[j]=G0[j]+0.0005*(t-900.)*(j as f64-3.);
        for k in 0..4 { b[k]+=f64::from(ATOMS[k][j])*y; }
    }
    for _ in 0..=180 {
        let (err,s)=residual(&g,&b,logp,&z,&mut x,&mut f);
        if err<2e-13 { for j in 0..8 { out[j]=x[j]*total; } return; }
        for u in 0..12 { for v in 0..12 {
            a[12*u+v]=if u<8 && v<8 { f64::from(u8::from(u==v))-x[v]/s }
                else if u<8 { f64::from(ATOMS[v-8][u]) }
                else if v<8 { f64::from(ATOMS[u-8][v])*x[v]/b[u-8] } else { 0. };
        }}
        for v in &mut f { *v= -*v; }
        solve(12,&mut a,&mut f);
        let mut h=1.; let mut accepted=false;
        for _ in 0..48 {
            let (mut next,mut work)=([0.;12],[0.;12]);
            for j in 0..12 { next[j]=z[j]+h*f[j]; }
            if residual(&g,&b,logp,&next,&mut x,&mut work).0<err { z=next; accepted=true; break; }
            h*=0.5;
        }
        assert!(accepted,"line search stalled");
    }
    panic!("iteration limit");
}

#[derive(Clone,Copy)]
struct Reaction { l: [i32;12], r: [i32;12], reversible: bool, a: f64, beta: f64, ea: f64 }

fn reaction(lhs: &[i32], rhs: &[i32], rev: bool, a: f64) -> Reaction {
    let mut q=Reaction{l:[0;12],r:[0;12],reversible:rev,a,beta:0.,ea:0.};
    q.l[..lhs.len()].copy_from_slice(lhs); q.r[..rhs.len()].copy_from_slice(rhs); q
}

fn mono(x: &[f64], a: &[i32], d: usize, mut p: f64) -> f64 {
    for (j,&v) in x.iter().enumerate() {
        let mut e=a[j];
        if j==d { if e==0 { return 0.; } p*=f64::from(e); e-=1; }
        for _ in 0..e { p*=v; }
    }
    p
}

fn kinetics(rx: &[Reaction], t: f64, g: &[f64], x: &[f64], progress: &mut [f64], f: &mut [f64], jac: &mut [f64]) {
    f.fill(0.); jac.fill(0.);
    let n=x.len(); let lt=t.ln(); let rt=R*t;
    for (i,r) in rx.iter().enumerate() {
        let k=if r.beta==0. && r.ea==0. { r.a } else { (r.a.ln()+(r.beta*lt-r.ea/rt)).exp() };
        let mut rev=0.;
        if r.reversible {
            let (mut dg,mut dn)=(0.,0);
            for j in 0..n { let nu=r.r[j]-r.l[j]; dg+=f64::from(nu)*g[j]; dn+=nu; }
            rev=(dg-f64::from(dn)*(LN_P0-rt.ln())).exp();
        }
        let right=|d| if rev!=0. { mono(x,&r.r,d,rev) } else { 0. };
        let w=k*(mono(x,&r.l,usize::MAX,1.)-right(usize::MAX));
        progress[i]=w;
        for j in 0..n { f[j]+=f64::from(r.r[j]-r.l[j])*w; }
        for c in 0..n {
            let d=k*(mono(x,&r.l,c,1.)-right(c));
            for j in 0..n { jac[n*j+c]+=f64::from(r.r[j]-r.l[j])*d; }
        }
    }
}

fn rates(i: usize, rx: &[Reaction], out: &mut [f64]) {
    let (mut x,mut g)=([0.;12],[0.;12]);
    for j in 0..12 { x[j]=0.125+((3*i+5*j)%64) as f64*0.015625; g[j]=(j as f64-5.)*0.03125; }
    let (w,rest)=out.split_at_mut(24); let (f,j)=rest.split_at_mut(12);
    kinetics(rx,(500+(11*i)%400) as f64,&g,&x,w,f,j);
}

fn reactor(i: usize, wgs: &[Reaction], rob: &[Reaction], out: &mut [f64]) {
    let even=i%2==0; let n=if even {4} else {3}; let mut h=0.00001;
    let mut x=[1.+(i%7) as f64*0.03125,if even {0.75} else {0.},0.,0.];
    let g=if even {[0.2,-0.1,-0.4,0.3]} else {[0.;4]};
    for _ in 0..56 {
        let (mut progress,mut f,mut a)=([0.;3],[0.;4],[0.;16]);
        kinetics(if even {wgs} else {rob},if even {900.} else {300.},&g,&x[..n],&mut progress,&mut f,&mut a);
        for j in 0..n { f[j]*=h; for k in 0..n { a[j*n+k]=f64::from(u8::from(j==k))-h*a[j*n+k]; } }
        solve(n,&mut a,&mut f);
        for j in 0..n { x[j]+=f[j]; }
        h*=1.22;
    }
    out.copy_from_slice(&x);
}

fn digest(xs: &[f64]) -> u32 {
    xs.iter().fold(2166136261, |h,&x| {
        assert!(x.abs()<1e8);
        let q=(100000.*x+if x<0. {-0.5} else {0.5}) as i64 as u32;
        (h^q).wrapping_mul(16777619)
    })
}

fn main() {
    let mut rx=[reaction(&[],&[],false,0.);24];
    for (i,q) in rx.iter_mut().enumerate() {
        q.l[i%12]=1; q.r[(i+1)%12]=1;
        if i%4!=0 { q.l[(i+3)%12]=1; q.r[(i+7)%12]=1; }
        q.a=0.25+0.0625*(i+1) as f64; q.beta=if i%3==0 {0.125} else {0.};
        q.ea=50.*(i+1) as f64; q.reversible=i%2!=0;
    }
    let w=[reaction(&[1,1,0,0],&[0,0,1,1],true,8.)];
    let r=[reaction(&[1,0,0],&[0,1,0],false,0.04),reaction(&[0,1,1],&[1,0,1],false,1e4),reaction(&[0,2,0],&[0,1,1],false,3e7)];
    let (mut a,mut b,mut d)=(vec![0.;4000],vec![0.;900000],vec![0.;200]);
    equilibrium(0,&mut a[..8]); rates(0,&rx,&mut b[..180]); reactor(0,&w,&r,&mut d[..4]); reactor(1,&w,&r,&mut d[..4]);
    let t0=Instant::now();
    for (i,x) in a.chunks_exact_mut(8).enumerate() { equilibrium(i,x); }
    let t1=Instant::now();
    for (i,x) in b.chunks_exact_mut(180).enumerate() { rates(i,&rx,x); }
    let t2=Instant::now();
    for (i,x) in d.chunks_exact_mut(4).enumerate() { reactor(i,&w,&r,x); }
    let t3=Instant::now();
    println!("{} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),digest(&a),digest(&b),digest(&d));
}
