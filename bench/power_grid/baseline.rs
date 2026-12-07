//! Rust baseline using the same binary64 power-flow and sequence kernels.
use std::time::Instant;

const N: usize = 64;
const M: usize = 100;
const R: usize = N - 1;
const SEED: u32 = 2166136261;
#[derive(Clone, Copy, Default)]
struct Z(f64, f64);
impl Z {
    fn add(self, b: Self) -> Self { Self(self.0+b.0, self.1+b.1) }
    fn sub(self, b: Self) -> Self { Self(self.0-b.0, self.1-b.1) }
    fn mul(self, b: Self) -> Self { Self(self.0*b.0-self.1*b.1, self.0*b.1+self.1*b.0) }
    fn scale(self, k: f64) -> Self { Self(self.0*k, self.1*k) }
    fn abs(self) -> f64 { self.0.abs().max(self.1.abs()) }
    fn div(self, b: Self) -> Self {
        let s=b.abs(); let (u,v,x,y)=(b.0/s,b.1/s,self.0/s,self.1/s);
        let d=u*u+v*v;
        Self((x*u+y*v)/d,(y*u-x*v)/d)
    }
}
struct Branch { f:usize, t:usize, r:f64, x:f64, bc:f64, tap:f64, shift:f64 }
fn mix(h:u32, q:u32) -> u32 { (h ^ q).wrapping_mul(16777619) }
fn hash1(h:u32, x:f64) -> u32 {
    let q=x*10000000.;
    mix(h,(q+if q<0. {-0.5} else {0.5}) as i64 as u32)
}
fn hash(h:u32, x:&[f64]) -> u32 { x.iter().fold(h,|q,&x|hash1(q,x)) }
fn hashz(h:u32, x:&[Z]) -> u32 { x.iter().fold(h,|q,&z|hash1(hash1(q,z.0),z.1)) }

fn fixture(skip:usize) -> Vec<Branch> {
    (0..M).filter(|&i|i!=skip).map(|i| {
        let f=if i<N {i} else {i*7%N};
        Branch {f,t:(f+if i<N {1} else {13+i%7})%N,
            r:0.01+0.001*(i%5) as f64,x:0.11+0.01*(i%7) as f64,bc:0.001*(1+i%4) as f64,
            tap:if i%19==0 {1.02} else {1.},shift:if i%23==0 {0.015} else {0.}}
    }).collect()
}
fn ybus(edges:&[Branch], grounded:bool) -> Vec<Z> {
    let mut y=vec![Z::default();N*N];
    if grounded { for i in 0..N { y[i*N+i]=Z(0.2,-0.8); } }
    for a in edges {
        let m=a.r.abs().max(a.x.abs()); let (u,v)=(a.r/m,a.x/m); let d=u*u+v*v;
        let (g,b)=((u/d)/m,(-v/d)/m); let bt=b+0.5*a.bc;
        let (c,s)=(a.shift.cos()/a.tap,a.shift.sin()/a.tap);
        let (gc,bc,gs,bs)=(g*c,b*c,g*s,b*s);
        for (i,j,z) in [(a.f,a.f,Z((g/a.tap)/a.tap,(bt/a.tap)/a.tap)),(a.f,a.t,Z(bs-gc,-(bc+gs))),
                        (a.t,a.f,Z(-(gc+bs),gs-bc)),(a.t,a.t,Z(g,bt))] {
            y[i*N+j]=y[i*N+j].add(z);
        }
    }
    y
}

// Partial-pivot elimination of the augmented real system.
fn solve(a:&[f64], b:Option<&[f64]>, n:usize, m:usize) -> Vec<f64> {
    let w=n+m;
    let mut u=vec![0.;n*w]; let mut x=vec![0.;n*m];
    for i in 0..n {
        u[i*w..i*w+n].copy_from_slice(&a[i*n..(i+1)*n]);
        if let Some(v)=b {u[i*w+n..(i+1)*w].copy_from_slice(&v[i*m..(i+1)*m]);}
        else {u[i*w+n+i]=1.;}
    }
    for k in 0..n {
        let mut p=k; let mut scale=0.0_f64;
        for i in 0..n { scale=scale.max(a[i*n+k].abs()); }
        for i in k+1..n { if u[i*w+k].abs()>u[p*w+k].abs() {p=i;} }
        let den=u[p*w+k];
        assert!(den.is_finite() && den.abs()>1e-15*scale);
        if p!=k { for j in k..w {u.swap(k*w+j,p*w+j);} }
        for i in k+1..n {
            let s=u[i*w+k]/den;
            if s!=0. {for j in k+1..w {u[i*w+j]-=s*u[k*w+j];}}
        }
    }
    for i in (0..n).rev() { for j in 0..m {
        let mut s=u[i*w+n+j];
        for k in i+1..n {s-=u[i*w+k]*x[k*m+j];}
        x[i*m+j]=s/u[i*w+i];
    }}
    x
}
fn powers(y:&[Z], v:&[f64], z:&mut [Z;N], s:&mut [f64;2*N]) {
    for i in 0..N {z[i]=Z(v[N+i]*v[i].cos(),v[N+i]*v[i].sin());}
    for i in 0..N {
        let mut c=Z::default();
        for j in 0..N {let u=y[i*N+j]; if u.0!=0.||u.1!=0. {c=c.add(u.mul(z[j]));}}
        s[i]=z[i].0*c.0+z[i].1*c.1; s[N+i]=z[i].1*c.0-z[i].0*c.1;
    }
}
fn mismatch(target:&[f64],s:&[f64],idx:&[usize],out:&mut [f64]) -> f64 {
    let mut max=0.0_f64;
    for (i,&j) in idx.iter().enumerate() {
        out[i]=target[j]-s[j]; assert!(out[i].is_finite()); max=max.max(out[i].abs());
    }
    max
}
fn jacobian(y:&[Z],z:&[Z],v:&[f64],s:&[f64],idx:&[usize]) -> Vec<f64> {
    let d=idx.len(); let mut a=vec![0.;d*d];
    for row in 0..d { for col in 0..d {
        let (i,j,qr,qc)=(idx[row]%N,idx[col]%N,row>=R,col>=R);
        let Z(g,b)=y[i*N+j]; let m=v[N+i];
        a[row*d+col]=if i==j {
            match (qr,qc) {(true,true)=>s[N+i]/m-b*m,(true,false)=>s[i]-g*(m*m),
                (false,true)=>s[i]/m+g*m,(false,false)=>-s[N+i]-b*(m*m)}
        } else if g==0.&&b==0. {0.} else {
            let x=z[i].0*z[j].0+z[i].1*z[j].1; let w=z[i].1*z[j].0-z[i].0*z[j].1;
            let (p,q)=(x*g+w*b,w*g-x*b);
            match (qr,qc) {(true,true)=>q/v[N+j],(true,false)=>-p,(false,true)=>p/v[N+j],(false,false)=>q}
        };
    }}
    a
}
fn nr_case(h:u32,scenario:usize) -> u32 {
    let y=ybus(&fixture(N+scenario),false);
    let mut v=[0.;2*N];let mut target=[0.;2*N];let mut z=[Z::default();N]; let mut s=[0.;2*N];
    let mut idx:Vec<usize>=(1..N).collect();
    for i in 0..N {
        let p=0.006*(1+(i*7+scenario*3)%13) as f64;
        v[N+i]=if i==0 {1.03} else if i%13==0 {1.01} else {1.};
        target[i]=if i==0 {0.} else if i%13==0 {0.08} else {-p};
        if i%13!=0 {target[N+i]=-0.35*p;idx.push(N+i);}
    }
    let mut err=vec![0.;idx.len()];
    for _ in 0..=24 {
        powers(&y,&v,&mut z,&mut s);
        let old=mismatch(&target,&s,&idx,&mut err);
        if old<=7e-13 {return hash(hash(h,&v),&s);}
        let delta=solve(&jacobian(&y,&z,&v,&s,&idx),Some(&err),idx.len(),1);
        let mut step=1.;let mut accepted=false;
        for _ in 0..14 {
            let mut next=v;
            for (&i,&x) in idx.iter().zip(&delta) {next[i]+=step*x;}
            if next[N..].iter().all(|&x|x>1e-8) {
                powers(&y,&next,&mut z,&mut s);
                if mismatch(&target,&s,&idx,&mut err)<old {v=next;accepted=true;break;}
            }
            step*=0.5;
        }
        assert!(accepted);
    }
    panic!("Newton did not converge")
}
fn ac_run() -> u32 { (0..20).fold(SEED,nr_case) }

fn root(p:&[usize],mut i:usize) -> usize {while p[i]!=i {i=p[i];} i}
fn connected(b:&[Branch],skip:usize) -> bool {
    let mut p=std::array::from_fn::<_,N,_>(|i|i);let mut left=N;
    for (i,e) in b.iter().enumerate() {if i!=skip {
        let a=root(&p,e.f);let t=root(&p,e.t);
        if a!=t {p[a.max(t)]=a.min(t);left-=1;if left==1 {return true;}}
    }}
    false
}
fn sens(a:&[f64],i:usize,j:usize) -> f64 {if i==0||j==0 {0.} else {a[(i-1)*R+j-1]}}
fn dc_run() -> u32 {
    let e=fixture(M); let mut a=vec![0.;R*R];let mut k=[0.;M];
    let mut h=vec![0.;M*N];let mut l=vec![0.;M*M];let mut bridge=[0_u32;M];
    for (i,b) in e.iter().enumerate() {
        let x=(1./b.x)/b.tap;k[i]=x;
        for (r,c,z) in [(b.f,b.f,x),(b.t,b.t,x),(b.f,b.t,-x),(b.t,b.f,-x)] {
            if r!=0&&c!=0 {a[(r-1)*R+c-1]+=z;}
        }
    }
    let inv=solve(&a,None,R,R);
    for (i,b) in e.iter().enumerate() {for j in 0..N {h[i*N+j]=k[i]*(sens(&inv,b.f,j)-sens(&inv,b.t,j));}}
    for (j,b) in e.iter().enumerate() {
        if !connected(&e,j) {bridge[j]=1;continue;}
        let den=1.-(h[j*N+b.f]-h[j*N+b.t]);assert!(den.abs()>1e-14);
        for i in 0..M {l[i*M+j]=if i==j {-1.} else {(h[i*N+b.f]-h[i*N+b.t])/den};}
    }
    bridge.into_iter().fold(hash(hash(SEED,&h),&l),mix)
}

// Gauss-Jordan on [Y|I], normalizing the complex row with a scaled divisor.
fn inverse(a:&[Z],scale:f64) -> Vec<Z> {
    let w=2*N;let mut u=vec![Z::default();N*w];let mut out=vec![Z::default();N*N];
    for i in 0..N {
        for j in 0..N {u[i*w+j]=a[i*N+j].scale(scale);}
        u[i*w+N+i]=Z(1.,0.);
    }
    for k in 0..N {
        let mut p=k;let mut mx=0.0_f64;
        for i in 0..N {mx=mx.max(a[i*N+k].scale(scale).abs());}
        for i in k+1..N {if u[i*w+k].abs()>u[p*w+k].abs(){p=i;}}
        let den=u[p*w+k];let s=den.abs();
        assert!(s.is_finite()&&s>1e-15*mx);
        if p!=k {for j in k..w {u.swap(k*w+j,p*w+j);}}
        for j in k+1..w {u[k*w+j]=u[k*w+j].div(den);}
        for i in 0..N {if i!=k {
            let f=u[i*w+k];
            if f.0!=0.||f.1!=0. {for j in k+1..w {u[i*w+j]=u[i*w+j].sub(f.mul(u[k*w+j]));}}
        }}
    }
    for i in 0..N {out[i*N..(i+1)*N].copy_from_slice(&u[i*w+N..(i+1)*w]);}
    out
}
fn phase(a:Z,b:Z,c:Z) -> [Z;3] {
    let bd=b.add(c);let d=b.sub(c);let h=a.sub(bd.scale(0.5));let s=-0.866_025_403_784_438_6;
    let j=Z(-s*d.1,s*d.0);
    [a.add(bd),h.add(j),h.sub(j)]
}
fn fault(h:u32,z0:&[Z],z1:&[Z],z2:&[Z],p:&[Z],k:usize,slg:bool) -> u32 {
    let j=k*N+k; let zf=Z(0.015,0.02);
    let d=if slg {z0[j].add(z1[j]).add(z2[j].add(zf.scale(3.)))} else {z1[j].add(zf)};
    let i1=p[k].div(d);let i0=if slg {i1} else {Z::default()};let i2=i0;
    let cur=phase(i0,i1,i2);
    let mut post=[Z::default();3*N];
    for i in 0..N {
        let q=i*N+k;
        post[3*i..3*i+3].copy_from_slice(&phase(z0[q].mul(i0.scale(-1.)),p[i].sub(z1[q].mul(i1)),z2[q].mul(i2.scale(-1.))));
    }
    hashz(hashz(h,&cur),&post)
}
fn sc_run() -> u32 {
    let y=ybus(&fixture(M),true);
    let (z0,z1,z2)=(inverse(&y,0.68),inverse(&y,1.),inverse(&y,0.88));
    let p=std::array::from_fn::<_,N,_>(|i|Z(1.+0.0005*(i%9) as f64,0.003*(i%5) as f64-0.005));
    let mut h=hashz(hashz(hashz(SEED,&z0),&z1),&z2);
    for k in 0..N {h=fault(h,&z0,&z1,&z2,&p,k,true);h=fault(h,&z0,&z1,&z2,&p,k,false);}
    h
}
fn main() {
    std::hint::black_box((ac_run(),dc_run(),sc_run()));
    let t=Instant::now();let a=ac_run();let t1=t.elapsed().as_nanos();
    let b=dc_run();let t2=t.elapsed().as_nanos();let c=sc_run();let t3=t.elapsed().as_nanos();
    println!("{} {} {} {a} {b} {c}",t1,t2-t1,t3-t2);
}
