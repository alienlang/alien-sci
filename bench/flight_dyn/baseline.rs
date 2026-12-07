// Matched scalar USSA76 + pitot calibration baseline, with native f64 and u32 digest.
use std::time::Instant;
const H:[f64;7]=[0.,11000.,20000.,32000.,47000.,51000.,71000.];
const T:[f64;7]=[288.15,216.65,216.65,228.65,270.65,270.65,214.65];
const P:[f64;7]=[101325.,22632.06397346293,5474.88866967778,868.0186847552274,110.90630555496588,66.93887311868727,3.9564204280407287];
const L:[f64;7]=[-0.0065,0.,0.001,0.0028,0.,-0.0028,-0.002];
const MOL:[f64;13]=[1.,0.999996,0.999989,0.999971,0.999941,0.999909,0.999870,0.999829,0.999786,0.999741,0.999694,0.999641,0.999579];
const GAS:f64=8314.32/28.9644;
const R0:f64=6356766.;
const G0:f64=9.80665;
fn log_one(x:f64)->f64 {
    if x.abs()>0.25 { return (1.+x).ln(); }
    let y=x/(2.+x); let yy=y*y; let mut p=0.;
    for j in (1..=10).rev() { p=1./f64::from(2*j+1)+yy*p; }
    (2.*y)*(1.+yy*p)
}
fn exp_one(x:f64)->f64 {
    if x.abs()>0.25 {return x.exp()-1.;}
    let mut p=1.; for j in (2..=16).rev() {p=1.+x*p/f64::from(j);} x*p
}
fn p7(x:f64)->f64 { ((x*x)*x)*x.sqrt() }
fn impact(m:f64)->f64 {
    let mm=m*m; let sonic=p7(1.2)-1.;
    if m<1. {let x=0.2*mm;let z=1.+x;return sonic.min(x*((1.+z*(1.+z))+z*(z*z)/(1.+z.sqrt())));}
    if m==1. {return sonic;}
    if m<1.00001 {let x=(m-1.)*(m+1.);return sonic+(1.+sonic)*exp_one(3.5*log_one(x)-2.5*log_one(1.1666666666666667*x));}
    let s=7.*mm-1.; (s/6.)*p7(7.2*mm/s)-1.
}
fn mach(q:f64)->f64 {
    let sonic=impact(1.);
    if q==sonic {return 1.;}
    if q<sonic {return (5.*exp_one(log_one(q)/3.5)).sqrt();}
    let (mut lo,mut hi)=(1.,(1.+q).sqrt());
    for k in (0..=80).rev() {
        let mid=0.5*(lo+hi); let p=impact(mid);
        if k==0 || mid==lo || mid==hi || p==q {return mid;}
        if p<q {lo=mid;} else {hi=mid;}
    }
    unreachable!()
}
fn condition(mut hash:u32,z:f64,tas:f64)->u32 {
    let h=R0*z/(R0+z); let mut i=6;
    while i>0 && h<H[i] {i-=1;}
    let dh=h-H[i]; let l=L[i]; let t0=T[i]; let dt=l*dh; let tm=t0+dt;
    let k=-G0/GAS; let p=P[i]*(if l==0. {k*dh/t0} else {(k/l)*log_one(dt/t0)}).exp();
    let f=if z>=86000. {MOL[12]} else if z<=80000. {1.} else {
        let x=(z-80000.)*0.002;let j=x as usize;MOL[j]+(MOL[j+1]-MOL[j])*(x-j as f64)
    };
    let tk=tm*f; let rt=GAS*tm; let a=(1.4*rt).sqrt(); let a0=(1.4*(GAS*288.15)).sqrt(); let g=R0/(R0+z);
    let d=p/rt;let mu=(1.458e-6*(tk*tk.sqrt()))/(tk+110.4);let m=tas/a;let q=impact(m);let ps=p/101325.;
    let cas=a0*mach(q*ps); let eas=m*(a0*ps.sqrt());
    for x in [(h+6000.)*100.,tk*1000.,tm*1000.,p*0.125,d*1e6,a*1000.,mu*1e11,G0*(g*g)*1000.,m*1e6,cas*1000.,eas*1000.,(p*q)*0.125] {
        hash=hash.wrapping_mul(1664525).wrapping_add((x+0.5) as u32);
    }
    hash
}
fn main(){
    let mut h=1;let t=Instant::now();
    for i in 0..50000 {h=condition(h,-5000.+f64::from(i*239%91001),3.+f64::from(i*191%119701)*0.01);}
    println!("{:.9} {}",t.elapsed().as_secs_f64()*1000.,h);
}
