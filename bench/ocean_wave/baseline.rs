//! Matched binary64 benchmark kernels and native unsigned checksums.
use std::f64::consts::TAU;
use std::time::Instant;

const CUTS: [f64;14] = [0.,0.25,0.5,0.75,0.875,1.,1.125,1.25,1.5,1.75,2.,2.4,2.8,3.2];
const DEPTHS: [f64;6] = [0.25,2.,12.,80.,1600.,100000.];
struct Rule { x: [f64;16], w: [f64;16] }
struct Wave { k: f64, c: f64, cg: f64, q: f64, om: f64 }

fn gauss(n: usize) -> Rule {
    let mut r=Rule{x:[0.;16],w:[0.;16]};
    for j in 0..n/2 {
        let mut x=(0.5*TAU*(j as f64+0.75)/(n as f64+0.5)).cos();
        let mut d=0.;
        for _ in 0..8 {
            let (mut a,mut b)=(1.,x);
            for k in 2..=n { (a,b)=(b,((2*k-1) as f64*x*b-(k-1) as f64*a)/k as f64); }
            d=n as f64*(a-x*b)/(1.-x*x); x-=b/d;
        }
        r.x[n/2-j-1]=x; r.w[n/2-j-1]=2./((1.-x*x)*d*d);
    }
    r
}
fn solve(b: f64) -> f64 {
    if b>=20. { return b; }
    let s=b.sqrt(); let mut q=s.max(b); let (mut l,mut h)=(q,s+b);
    for _ in 0..60 {
        let u=-(-2.*q).exp_m1(); let t=u/(2.-u); let f=q*t-b;
        if f.abs()<=5e-16*b { break; }
        if f<0. { l=q; } else { h=q; }
        let x=q-f/(t+q*((1.-t)*(1.+t)));
        q=if x>l && x<h { x } else { 0.5*(l+h) };
    }
    q
}
fn wave(period: f64,d: f64) -> Wave {
    let om=TAU/period; let q=solve(om*((om/9.81)*d)); let k=q/d; let c=om/k;
    let x=2.*q; let g=if q>24. { 0. } else { (2.*x)*(-x).exp()/(-(-2.*x).exp_m1()) };
    Wave{k,c,cg:c*(0.5*(1.+g)),q,om}
}
fn mix(h: u64,v: f64) -> u64 { (h*65599+(10000.*(v+100.)+0.5) as u64)%1000000007 }
fn rays(_: &Rule) -> u64 {
    let mut h=0;
    for i in 0..50000 {
        let t=4.+0.009*((i%947) as f64); let d=DEPTHS[i%6]*(1.+0.00025*((i%277) as f64)); let a=-0.55+0.002*((i%550) as f64);
        let (x,y)=(wave(t,200.+(i%67) as f64),wave(t,d)); let s=(a.sin()/x.c)*y.c; let ct=((1.-s)*(1.+s)).sqrt();
        h=mix(mix(mix(mix(h,y.k),y.cg),2.4*((x.cg/y.cg).sqrt()*(a.cos()/ct).sqrt())),s.atan2(ct));
    }
    h
}
fn shape(u: f64,lg: f64) -> f64 {
    if u>3.2 { return 0.; }
    let w=u*u;
    let en=if lg!=0. && u>0.25 { let x=(1.-u)/(u*(if u>1. {0.07} else {0.09})); (lg*(-0.5*(x*x)).exp()).exp() } else { 1. };
    (-1.25*(w*w)).exp()*en
}
fn norm(u: f64,lg: f64) -> f64 { (u*(u*u))*shape(u,lg) }
fn area(gl: &Rule,lg: f64) -> f64 {
    if lg==0. { return 0.2; }
    let mut sum=0.;
    for pair in CUTS.windows(2) {
        let a=pair[0]; let half=0.5*(pair[1]-a); let mid=a+half; let mut local=0.;
        for j in 0..8 { let x=half*gl.x[j]; local+=gl.w[j]*(norm(mid-x,lg)+norm(mid+x,lg)); }
        sum+=half*local;
    }
    sum
}
fn node(l: f64,lg: f64) -> [f64;4] {
    let u=l.exp(); let u2=u*u; let z=shape(u,lg); let z2=z*u2;
    [z2*u2,z2*u,z2,z]
}
fn moments(gl: &Rule,wp: f64,lg: f64,scale: f64,mut h: u64) -> u64 {
    let edges=[wp.ln()-7.0_f64.ln(),-1.3862943611198906,0.,wp.ln()-0.35_f64.ln()];
    let mut m=[0.;4];
    for pair in edges.windows(2) {
        let a=pair[0]; let step=(pair[1]-a)/8.; let half=0.5*step;
        for i in 0..8 {
            let mid=a+(i as f64+0.5)*step; let mut sum=[0.;4];
            for j in 0..8 {
                let x=half*gl.x[j]; let (v,w)=(node(mid-x,lg),node(mid+x,lg));
                for k in 0..4 { sum[k]+=gl.w[j]*(v[k]+w[k]); }
            }
            for k in 0..4 { m[k]+=half*sum[k]; }
        }
    }
    for (k,n) in [0,1,2,4].into_iter().enumerate() {
        let mut x=scale*m[k]; for _ in 0..n { x*=wp; } h=mix(h,x);
    }
    h
}
fn seas(gl: &Rule) -> u64 {
    let mut h=0;
    for i in 0..200 {
        let hs=1.5+0.013*i as f64; let wp=0.75+0.0025*(i%71) as f64; let lg=(1.+0.025*(i%101) as f64).ln();
        let a0=0.25*hs; let scale=(a0*a0)/area(gl,lg); let step=(7.-0.35)/256.;
        let (mut a,mut om,mut k,mut phi)=([0.;256],[0.;256],[0.;256],[0.;256]); let mut rng=(77+i) as u32;
        h=moments(gl,wp,lg,scale,h);
        for j in 0..256 {
            om[j]=0.35+step*(j as f64+0.5); k[j]=wave(TAU/om[j],17.).k;
            let u=wp/om[j]; let u2=u*u; let s=(scale/wp)*((u*(u2*u2))*shape(u,lg));
            a[j]=(2.*(step*s)).sqrt(); rng=rng.wrapping_mul(1664525).wrapping_add(1013904223); phi[j]=1.4629180792671596e-9*rng as f64;
        }
        for t in 0..128 {
            let mut y=0.;
            for j in 0..256 { y+=a[j]*((om[j]*(t as f64*0.125)-k[j]*0.75)+phi[j]).cos(); }
            h=mix(h,y);
        }
    }
    h
}
fn force(s: f64,q: f64,den: f64,speed: f64,fi: f64,fd: f64) -> f64 {
    let ch=(-q*s).exp()*(den*(1.+((-2.*(1.-s))*q).exp())); let u=speed*ch;
    fd*(u*u.abs())+fi*ch
}
fn pile(gl: &Rule) -> u64 {
    let mut h=0;
    let y=wave(7.2,12.); let den=0.5*(1.+(9.81/y.c)/y.om); let u=1.1*y.om;
    let cd=((0.5*1025.)*1.2)*1.4; let mass=(((0.7853981633974483*1025.)*1.9)*1.4)*1.4;
    for i in 0..5000 {
        let ph=TAU*(i as f64/5000.); let speed=u*ph.cos(); let fi=mass*((u*y.om)*ph.sin()); let (mut f,mut m)=(0.,0.);
        for j in 0..16 {
            let x=0.5*gl.x[j]; let (s,t)=(0.5-x,0.5+x); let (a,b)=(force(s,y.q,den,speed,fi,cd),force(t,y.q,den,speed,fi,cd));
            f+=gl.w[j]*(a+b); m+=gl.w[j]*((1.-s)*a+(1.-t)*b);
        }
        h=mix(mix(h,1e-5*((0.5*f)*12.)),1e-5*(((0.5*m)*12.)*12.));
    }
    h
}
fn main() {
    let name=std::env::args().nth(1).unwrap_or_default();
    let f: fn(&Rule)->u64=match name.as_str() { "rays"=>rays,"seas"=>seas,"pile"=>pile,_=>std::process::exit(2) };
    let gl=gauss(if name=="pile" {32} else {16});
    let warm=std::hint::black_box(f(&gl)); let start=Instant::now(); let h=std::hint::black_box(f(&gl)); let ns=start.elapsed().as_nanos();
    assert_eq!(h,warm); println!("{name} {ns} {h}");
}
