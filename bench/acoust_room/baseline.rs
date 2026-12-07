//! Matched acoustics baseline using native float and integer widths.
use std::{env, time::Instant};
const PI: f64 = std::f64::consts::PI;

fn rir() -> Vec<f64> {
    let (l,s,m)=([8.,6.,4.],[1.27,2.31,1.89],[5.31,3.81,2.3]);
    let wall=[[0.71f64,0.87],[0.66,0.74],[0.70,0.82]];
    let (mut d,mut a)=([[0.;25];3],[[0.;25];3]);
    for ax in 0..3 {
        let (mut lo,mut hi)=([1.;8],[1.;8]);
        for j in 1..8 {lo[j]=lo[j-1]*wall[ax][0];hi[j]=hi[j-1]*wall[ax][1];}
        for j in -12i32..=12 {
            let n=j.unsigned_abs() as usize;
            let low=(n+usize::from(j<0))/2;
            a[ax][(j+12) as usize]=lo[low]*hi[n-low];
            d[ax][(j+12) as usize]=if j&1!=0 {(j+1) as f64*l[ax]-(s[ax]+m[ax])} else {j as f64*l[ax]+(s[ax]-m[ax])};
        }
    }
    let mut h=vec![0.;16384];
    for i in -12i32..=12 {
        let r1=12-i.abs();
        for j in -r1..=r1 {
            let r2=r1-j.abs();
            for k in -r2..=r2 {
                let (i,j,k)=((i+12) as usize,(j+12) as usize,(k+12) as usize);
                let (x,y,z)=(d[0][i],d[1][j],d[2][k]);
                let scale=x.abs().max(y.abs()).max(z.abs());
                let (x,y,z)=(x/scale,y/scale,z/scale);
                let dist=scale*(x*x+y*y+z*z).sqrt();let delay=dist/343.*48000.;
                if delay>16383. {continue;}
                let gain=a[0][i]*a[1][j]*a[2][k]/(4.*PI*dist);
                let base=delay as i32;
                let u=delay-base as f64;let sn=(PI*u.min(1.-u)).sin()/PI;
                if u==0. {h[base as usize]+=gain;continue;}
                for j in -7..=8 {
                    let n=base+j;
                    if (0..16384).contains(&n) {
                        let x=j as f64-u;let v=if j&1==0 {-sn} else {sn};
                        h[n as usize]+=gain*(v/x)*(0.5*(1.+(PI*x/8.).cos()));
                    }
                }
            }
        }
    }
    h
}

fn duct() -> Vec<f64> {
    let z0=343./0.02;
    (0..4000).map(|i| {
        let f=50.+0.75*i as f64;
        let (mut a,mut b,mut c,mut d,mut s)=(1.,0.,0.,1.,1.);
        for j in 0..8 {
            let stub=j==3;
            let (l,area)=if stub {(0.217,0.009)} else {(0.075+0.011*j as f64,0.02+0.001*j as f64)};
            let z=343./area;
            let (v,u)=(f/(343./(4.*l))*(PI/2.)).sin_cos();
            let (aa,bb,cc)=if stub {s*=u.abs();(u.abs(),0.,(if u<0. {-v} else {v})/z)} else {(u,z*v,v/z)};
            (a,b,c,d)=(a*aa-b*cc,a*bb+b*aa,c*aa+d*cc,-c*bb+d*aa);
        }
        20.*(0.5*(a+d).hypot(b/z0+c*z0)/s).log10()
    }).collect()
}

#[derive(Copy,Clone,Default)]
struct Z(f64,f64);
impl Z {
    fn add(self,x:Self)->Self {Self(self.0+x.0,self.1+x.1)}
    fn sub(self,x:Self)->Self {Self(self.0-x.0,self.1-x.1)}
    fn mul(self,x:Self)->Self {Self(self.0*x.0-self.1*x.1,self.0*x.1+self.1*x.0)}
    fn scale(self,x:f64)->Self {Self(self.0*x,self.1*x)}
    fn conj(self)->Self {Self(self.0,-self.1)}
    fn abs(self)->f64 {self.0.hypot(self.1)}
    fn cis(x:f64)->Self {let (s,c)=x.sin_cos();Self(c,s)}
}
fn fft(x:&mut [Z], inv:bool) {
    let n=x.len();let mut j=0;
    for i in 1..n {
        let mut b=n>>1;
        while j&b!=0 {j^=b;b>>=1;}
        j^=b;if i<j {x.swap(i,j);}
    }
    let mut l=2;
    while l<=n {
        let w=Z::cis((if inv {2.} else {-2.})*PI/l as f64);
        for block in x.chunks_exact_mut(l) {
            let (lo,hi)=block.split_at_mut(l/2);let mut t=Z(1.,0.);
            for (a,b) in lo.iter_mut().zip(hi.iter_mut()) {let z=b.mul(t);*b=a.sub(z);*a=a.add(z);t=t.mul(w);}
        }
        l*=2;
    }
}
fn sample(i:i32,f:i32)->f64 { (((i*11939)^(i*i*733+f*517))&1023) as f64 /512. -1. }
fn gcc(f:i32,ch:i32)->f64 {
    let (mut a,mut b,mut p)=([Z::default();1024],[Z::default();1024],[Z::default();4096]);
    let d=5+(3*f+2*ch)%13;
    for i in 0..1024 {
        let j=i as i32;a[i]=Z(sample(j,f),0.);b[i]=Z(0.74*sample((j-d)&1023,f)+0.26*sample((j-d-1)&1023,f),0.);
    }
    fft(&mut a,false);fft(&mut b,false);
    let mx=(0..=512).map(|j|a[j].abs()*b[j].abs()).fold(0.,f64::max);
    for j in 0..=512 {
        let z=a[j].conj().mul(b[j]); let m=z.abs();
        if m<=mx*1e-12 {continue;}
        p[j]=z.scale(1./m);
        if j==512 {p[j]=Z(p[j].0*0.5,0.);}
        if j>0 {p[4096-j]=p[j].conj();}
    }
    fft(&mut p,true);
    let at=|i:i32|p[(i&4095) as usize].0;
    let mut j=-128i32;for i in -127..=128 {if at(i)>at(j) {j=i;}}
    if j.abs()==128 {return j as f64/4.;}
    let (l,m,r)=(at(j-1),at(j),at(j+1));(j as f64+0.5*(l-r)/((l-m)+(r-m)))/4.
}
fn steer(f:f64,d:f64)->[Z;8] {std::array::from_fn(|i|Z::cis((2.*PI*(f/343.))*(0.085*i as f64*d)))}
fn hdot(x:&[Z;8],y:&[Z;8])->Z { x.iter().zip(y).fold(Z(0.,0.),|a,(x,y)|a.add(x.conj().mul(*y))) }
fn orth(x:&[Z;8],y:&mut [Z;8]) { let z=hdot(x,y);for (a,b) in x.iter().zip(y) {*b=b.sub(a.mul(z));} }
fn unit(x:&mut [Z;8]) { let n=1./hdot(x,x).0.sqrt();for z in x {*z=z.scale(n);} }
fn music(out:&mut [f64],frame:i32,freq:f64) {
    let a=steer(freq,-0.194+0.001*(frame%7) as f64);let b=steer(freq,0.257-0.001*(frame%5) as f64);
    let mut p=std::array::from_fn(|i|a[i].add(b[i].scale(0.25)));
    let mut q=std::array::from_fn(|i|a[i].scale(0.4).sub(b[i].scale(0.7)));
    unit(&mut p);orth(&p,&mut q);unit(&mut q);
    for (i,k) in out.iter_mut().take(41).enumerate() {
        let mut z=steer(freq,-0.5+0.025*i as f64);orth(&p,&mut z);orth(&q,&mut z);*k=1./hdot(&z,&z).0.max(1e-28);
    }
}
fn array()->Vec<f64> {
    let mut out=vec![0.;4450];
    for (i,f) in out.chunks_exact_mut(89).enumerate() {
        let i=i as i32;
        for (ch,x) in f[..7].iter_mut().enumerate(){*x=gcc(i,ch as i32);}
        music(&mut f[7..48],i,950.);music(&mut f[48..],i,1700.);
    }
    out
}
fn main() {
    let name=env::args().nth(1).expect("workload argument");let start=Instant::now();
    let out=match name.as_str() {"rir"=>rir(),"duct"=>duct(),"array"=>array(),_=>panic!("unknown workload")};
    let ms=start.elapsed().as_secs_f64()*1e3;
    let mut h=2166136261u32;
    for v in out {assert!(v.is_finite());let q=(v/(1.+v.abs())*1e7).round() as i32;h=(h^(q as u32)).wrapping_mul(16777619);}
    println!("{ms:.9} {h}");
}
