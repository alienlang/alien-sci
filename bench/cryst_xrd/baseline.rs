//! Matched crystallography benchmark with binary64 and native integer indices.
use std::f64::consts::PI;
use std::time::Instant;

type Cell = [f64; 6];
type P3 = [f64; 3];
type Peak = [f64; 2];
#[derive(Clone, Copy)]
struct Site { el: usize, p: P3, b: f64 }
struct Phase { c: Cell, sites: Vec<Site> }
const FF: [[f64;9];4] = [
    [6.2915,3.0353,1.9891,1.541,2.4386,32.3337,0.6785,81.6937,1.1407],
    [13.338,7.1676,5.6158,1.6735,3.5828,0.247,11.3966,64.8126,1.191],
    [6.4202,1.9002,1.5936,1.9646,3.0387,0.7426,31.5472,85.0886,1.1151],
    [3.0485,2.2868,1.5463,0.867,13.2771,5.7011,0.3239,32.9089,0.2508],
];
const FCC: [P3;4] = [[0.,0.,0.],[0.,0.5,0.5],[0.5,0.,0.5],[0.5,0.5,0.]];
const AL: [P3;4] = [[0.,0.,0.3522],[0.,0.,-0.3522],[0.,0.,0.8522],[0.,0.,0.1478]];
const OX: [P3;6] = [[0.306,0.,0.25],[0.,0.306,0.25],[-0.306,-0.306,0.25],[-0.306,0.,0.75],[0.,-0.306,0.75],[0.306,0.306,0.75]];
const CENTER: [P3;3] = [[0.,0.,0.],[2./3.,1./3.,1./3.],[1./3.,2./3.,2./3.]];
fn sq(x: f64) -> f64 { x*x }
fn cell_cos(a: f64) -> f64 { if a==PI/2. {0.} else {a.cos()} }
fn sum_error(a:f64,b:f64,s:f64) -> f64 { let v=s-a; (a-(s-v))+(b-v) }
fn complement(s:f64,e:f64) -> f64 { (PI/2.-0.5*s)+(6.123233995736766e-17-0.5*e) }
fn gap(a:f64,b:f64,c:f64) -> f64 { 0.5*(if a<b {a+(b-c)} else {b+(a-c)}) }
fn cell(a:f64,b:f64,c:f64,alpha:f64,beta:f64,gamma:f64) -> Cell {
    let (sg,cb,cg)=(gamma.sin(),cell_cos(beta),cell_cos(gamma));
    let ab=alpha+beta; let sum=ab+gamma; let s=0.5*sum; let err=sum_error(alpha,beta,ab);
    let t=if s<=PI/2. {s} else {2.*complement(s,0.5*(err+sum_error(ab,gamma,sum)))};
    let ortho=alpha==PI/2.&&beta==PI/2.;
    let z=if ortho {c} else {c*((4.*t.sin()*gap(beta,gamma,alpha).sin()*(gap(alpha,gamma,beta).sin()*gap(alpha,beta,gamma).sin())).sqrt()/sg)};
    let d=0.5*(alpha-beta); let gh=0.5*gamma;
    let y=if ortho||gamma==PI/2. {cell_cos(alpha)} else if gamma<PI/2. {
        2.*(cb*sq(gh.sin())-(0.5*ab).sin()*d.sin())
    } else {2.*(complement(ab,err).sin()*d.cos()-cb*sq(gh.cos()))};
    [a,b*cg,b*sg,c*cb,c*(y/sg),z]
}
fn motif(ss:&mut Vec<Site>,el:usize,m:&[P3],t:P3,b:f64) {
    for p in m { ss.push(Site{el,p:[p[0]+t[0],p[1]+t[1],p[2]+t[2]],b}); }
}
fn fixtures() -> ([Phase;3],[Cell;4]) {
    let r=PI/2.;
    let mut p=[Phase{c:cell(5.431,5.431,5.431,r,r,r),sites:vec![]},
        Phase{c:cell(3.615,3.615,3.615,r,r,r),sites:vec![]},
        Phase{c:cell(4.759,4.759,12.991,r,r,2.*PI/3.),sites:vec![]}];
    motif(&mut p[0].sites,0,&FCC,[0.;3],0.); motif(&mut p[0].sites,0,&FCC,[0.25;3],0.);
    motif(&mut p[1].sites,1,&FCC,[0.;3],0.);
    for t in CENTER { motif(&mut p[2].sites,2,&AL,t,0.35); motif(&mut p[2].sites,3,&OX,t,0.5); }
    (p,std::array::from_fn(|i| cell(4.1+0.1*i as f64,5.3,6.7,1.02,1.28+0.03*i as f64,1.39)))
}
fn reciprocal(c:Cell) -> Cell {
    let t=2.*PI;
    let (ax,by,cz)=(t/c[0],t/c[2],t/c[5]);
    let ay=-c[1]*ax/c[2]; let (az,bz)=(-(c[3]*ax+c[4]*ay)/c[5],-c[4]*by/c[5]);
    [ax,ay,by,az,bz,cz]
}
fn power(ss:&[Site],h:f64,k:f64,l:f64,s:f64) -> f64 {
    let (mut re,mut im,mut er,mut ei)=(0.,0.,0.,0.);
    for a in ss {
        let mut p=((h*a.p[0].fract()).fract()+(k*a.p[1].fract()).fract()+(l*a.p[2].fract()).fract()).fract();
        if p>0.5 {p-=1.} else if p< -0.5 {p+=1.}
        let (r,j)=match p { 0. => (1.,0.), 0.5 | -0.5 => (-1.,0.), 0.25 => (0.,1.), -0.25 => (0.,-1.), _=>((2.*PI*p).cos(),(2.*PI*p).sin()) };
        let c=FF[a.el];
        let f=(c[0]*(-c[4]*s).exp()+c[1]*(-c[5]*s).exp()+c[2]*(-c[6]*s).exp()+c[3]*(-c[7]*s).exp()+c[8])*(-a.b*s).exp();
        let (u,v)=(f*r-er,f*j-ei); let (nr,ni)=(re+u,im+v);
        (er,ei,re,im)=((nr-re)-u,(ni-im)-v,nr,ni);
    }
    sq(re)+sq(im)
}
fn merge_sort(a:&mut [Peak],t:&mut [Peak]) {
    let n=a.len(); if n<2 { return; } let m=n/2;
    merge_sort(&mut a[..m],&mut t[..m]); merge_sort(&mut a[m..],&mut t[m..]);
    let (mut i,mut j)=(0,m);
    for out in &mut t[..n] {
        if i<m&&(j==n||a[i][0]<=a[j][0]) { *out=a[i]; i+=1; } else { *out=a[j]; j+=1; }
    }
    a.copy_from_slice(&t[..n]);
}
fn extent(d:f64,s:f64,wave:f64) -> i32 { let x=2.*s*d/wave; (x+1e-12*(1.+x)) as i32 }
fn pattern(p:&Phase,wave:f64,points:usize) -> f64 {
    let c=p.c; let [ax,ay,by,az,bz,cz]=reciprocal(c); let s=(50.*PI/180.).sin();
    let (hm,km,lm)=(extent(c[0],s,wave),extent((sq(c[1])+sq(c[2])).sqrt(),s,wave),extent((sq(c[3])+sq(c[4])+sq(c[5])).sqrt(),s,wave));
    let mut a=Vec::new();
    for h in 0..=hm { for k in -km..=km { for l in -lm..=lm {
        if h==0&&(k<0||(k==0&&l<=0)) {continue;}
        let (fh,fk,fl)=(h as f64,k as f64,l as f64);
        let s0=(sq(ax*fh)+sq(ay*fh+by*fk)+sq(az*fh+bz*fk+cz*fl)).sqrt()/(4.*PI); let t=s0*wave;
        if t<=0.||t>=1. {continue;}
        let angle=t.atan2(((1.-t)*(1.+t)).sqrt())*(360./PI);
        if !(10. ..=100.).contains(&angle) {continue;}
        let (pwr,t2)=(power(&p.sites,fh,fk,fl,sq(s0)),sq(t));
        if pwr>1e-26 { a.push([angle,2.*pwr*(1.+sq(1.-2.*t2))/(t2*((1.-t)*(1.+t)).sqrt())]); }
    } } }
    let mut tmp=vec![[0.;2];a.len()]; merge_sort(&mut a,&mut tmp);
    let mut m=0;
    for i in 0..a.len() {
        if m>0&&a[i][0]-a[m-1][0]<=1e-9 { a[m-1][1]+=a[i][1]; }
        else { a[m]=a[i]; m+=1; }
    }
    let (ga,lo)=(0.65*0.9394372786996513/0.17,0.35*0.6366197723675814/0.17);
    let mut sum=0.;
    for i in 0..points {
        let x=10.+0.0225*i as f64; let mut y=0.;
        for [a,w] in &a[..m] { let u=sq((x-a)/0.17); y+=w*(ga*(-2.772588722239781*u).exp()+lo/(1.+4.*u)); }
        sum+=(1+i%17) as f64*y;
    }
    sum
}
fn powder(p:&[Phase;3],n:usize,points:usize) -> f64 {
    let mut sum=0.;
    for i in 0..n { let w=1.540598+0.00001*i as f64; let mut y=0.; for a in p { y+=pattern(a,w,points); } sum+=y; }
    sum
}
fn diff(i:usize,a:usize,b:usize,c:usize,d:usize) -> f64 { ((i*a+b)%1009) as f64/1009.-((i*c+d)%1009) as f64/1009. }
fn image(c:Cell,x:f64,y:f64,z:f64) -> f64 {
    let (x,y,z)=(x-x.round(),y-y.round(),z-z.round()); let mut best=f64::INFINITY;
    for i in -1..=1 { for j in -1..=1 { for k in -1..=1 {
        let (u,v,w)=(x+i as f64,y+j as f64,z+k as f64);
        let d=sq(c[0]*u+c[1]*v+c[3]*w)+sq(c[2]*v+c[4]*w)+sq(c[5]*w);
        if d<best {best=d;}
    } } }
    best.sqrt()
}
fn pairs(cs:&[Cell;4],n:usize) -> f64 {
    let mut sum=0.;
    for i in 0..n { let c=cs[i&3]; let b=reciprocal(c);
        sum+=image(c,diff(i,17,29,37,11),diff(i,31,7,67,3),diff(i,41,5,73,19))+0.125*(b[0]+b[1]+b[3]+b[2]+b[4]+b[5]); }
    sum
}
fn graphene(x:f64,y:f64) -> f64 {
    let (u,v)=(0.8660254037844386*x,1.5*y); let d=u.abs()-2.0943951023931953;
    let re=if d.abs()<0.125 {-4.*(0.5*(u.abs()+2.0943951023931953)).sin()*(0.5*d).sin()} else {1.+2.*u.cos()};
    (re-2.*sq((0.5*v).sin())).hypot(v.sin())
}
fn bin(x:f64) -> usize { ((x+12.51)/0.3967) as usize }
fn dos(n:usize) -> i64 {
    let mut h=[0_i64;320]; let step=2.*PI/n as f64;
    for i in 0..n { for j in 0..n {
        let (x,y,z)=(step*i as f64-PI,step*j as f64-PI,step*((i*31+j*17)%n) as f64-PI);
        let g=graphene((x-y)*0.5773502691896258,(x+y)/3.);
        let (u,v,w)=(y+z,x+z,x+y);
        let (a,b,c)=((0.5*(u-x)).cos(),(0.5*(v-y)).cos(),(0.5*(w-z)).cos());
        h[bin(-g)]+=1; h[64+bin(g)]+=1; h[128+bin(-2.*(x.cos()+y.cos()+z.cos()))]+=1;
        h[192+bin(-8.*((0.5*u).cos()*(0.5*v).cos()*(0.5*w).cos()))]+=1; h[256+bin(-4.*(a*b+b*c+c*a))]+=1;
    } }
    h.iter().enumerate().map(|(i,v)| (i as i64+1)*v).sum()
}
const GN:[f64;6]=[0.1252334085114689,0.3678314989981802,0.5873179542866175,0.7699026741943047,0.9041172563704749,0.9815606342467192];
const GW:[f64;6]=[0.24914704581340277,0.2334925365383548,0.20316742672306592,0.16007832854334622,0.10693932599531843,0.04717533638651183];
const SCALES:[f64;8]=[0.0001,0.001,0.01,0.1,1.,10.,100.,1000.];
fn cv_node(t:f64,y:f64) -> f64 {
    let x=t*y; let z=sq(x);
    let u=if x<0.5 {1.-0.5*x+z*(0.08333333333333333+z*(-0.001388888888888889+z*(0.00003306878306878307+
        z*(-8.267195767195768e-7+z*(2.08767569878681e-8+z*(-5.284190138687493e-10+z*1.338253653068468e-11))))))}
        else {let e=(-x).exp(); x*e/(1.-e)};
    sq(t)*(u*(u+x))
}
fn cv(y:f64) -> f64 {
    if y>=50. {let z=1./y; return 233.78181848160585*(sq(z)*z);}
    if y<0.01 {let z=sq(y); return 3.*(1.+z*(-0.05+z*(0.0017857142857142857-z*0.00005511463844797178)));}
    let n=(1.+0.5*y) as usize; let step=1./n as f64; let half=0.5*step; let mut sum=0.;
    for i in 0..n { let m=step*(0.5+i as f64); let mut v=0.;
        for j in 0..6 { let d=half*GN[j]; v+=GW[j]*(cv_node(m-d,y)+cv_node(m+d,y)); } sum+=v; }
    9.*(half*sum)
}
fn heat(n:usize) -> f64 { (0..n).map(|i| cv(1./(SCALES[i/1250]*(1.+0.0072*(i%1250) as f64)))).sum() }
fn main() {
    let (p,c)=fixtures(); let w=powder(&p,1,4000)+pairs(&c,500)+dos(20) as f64+heat(500); assert!(std::hint::black_box(w)>0.);
    let t0=Instant::now(); let a=(0.01*powder(&p,50,4000)).round() as i64;
    let t1=Instant::now(); let b=(1000.*pairs(&c,25000)).round() as i64;
    let t2=Instant::now(); let d=dos(200)+(1000.*heat(10000)).round() as i64; let t3=Instant::now();
    println!("{} {} {} {a} {b} {d}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos());
}
