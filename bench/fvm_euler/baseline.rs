//! Scalar Rust counterpart of the C11 kernels; arrays store the same cell-major fields.
use std::{env, time::Instant};
const G: f64 = 1.4;
type P = [f64; 4];

fn energy([d, u, v, p]: P) -> f64 { p/(G-1.) + (0.5*d)*(u*u+v*v) }
fn physical([d,u,v,p]: P, e: f64) -> P { let j=d*u; [j,j*u+p,j*v,u*(e+p)] }
fn correction(q: P, e: f64, s: f64, sm: f64, d: f64, es: f64) -> P {
    let f=physical(q,e); let m=s*(d-q[0]);
    [f[0]+m,f[1]+s*(d*sm-f[0]),f[2]+m*q[2],f[3]+s*(es-e)]
}
fn hllc(l: P, r: P) -> P {
    let [dl,ul,vl,pl]=l; let [dr,ur,vr,pr]=r;
    let el=energy(l); let er=energy(r);
    if ul==ur && pl==pr { return if ul>=0. {physical(l,el)} else {physical(r,er)}; }
    let a=dl.sqrt(); let b=dr.sqrt(); let (w,z)=(a/(a+b), b/(a+b));
    let (du,dv,u)=(ur-ul,vr-vl,w*ul+z*ur);
    let (cl2,cr2)=(G*(pl/dl),G*(pr/dr)); let (cl,cr)=(cl2.sqrt(),cr2.sqrt());
    let c=((w*cl2+z*cr2)+(0.5*(G-1.)*(w*z))*(du*du+dv*dv)).sqrt();
    let sl=(ul-cl).min(ur-cr).min(u-c); let sr=(ul+cl).max(ur+cr).max(u+c);
    if sl>=0. {return physical(l,el);} if sr<=0. {return physical(r,er);}
    let (a,b)=(dl*(sl-ul),dr*(sr-ur));
    let sm=((pr-pl)+(a*ul-b*ur))/(a-b); let ps=pl+a*(sm-ul);
    if sm>sl && sm<sr {
        let (ds,dt)=(a/(sl-sm),b/(sr-sm));
        let le=((sl-ul)*el+(ps*sm-pl*ul))/(sl-sm); let re=((sr-ur)*er+(ps*sm-pr*ur))/(sr-sm);
        if ds>0. && dt>0. && le>(0.5*ds)*(sm*sm+vl*vl) && re>(0.5*dt)*(sm*sm+vr*vr) {
            return if sm>=0. {correction(l,el,sl,sm,ds,le)} else {correction(r,er,sr,sm,dt,re)};
        }
    }
    let fl=physical(l,el); let fr=physical(r,er);
    let dv=[dr-dl,fr[0]-fl[0],dr*vr-dl*vl,er-el];
    let (a,b)=(sr/(sr-sl),-sl/(sr-sl));
    std::array::from_fn(|k| (a*fl[k]+b*fr[k])+(a*sl)*dv[k])
}
fn good([d,u,v,p]: P) -> bool { d>0. && p>0. && p.is_finite() && u.is_finite() && v.is_finite() }
fn prim1([d,j,e]: [f64;3]) -> P { let u=j/d; [d,u,0.,(G-1.)*(e-(0.5*u)*j)] }
fn prim2([d,j,k,e]: P, vert: bool) -> P {
    let (u,v)=(j/d,k/d); let p=(G-1.)*(e-0.5*(u*j+v*k));
    if vert {[d,v,u,p]} else {[d,u,v,p]}
}
fn weno(mut a:f64,mut b:f64,mut c:f64,mut d:f64,mut e:f64)->f64 {
    let s=a.abs().max(b.abs()).max(c.abs()).max(d.abs()).max(e.abs());
    if s==0. {return 0.;}
    if s!=1. {a/=s;b/=s;c/=s;d/=s;e/=s;}
    let (ab,bc,cd,de)=(b-a,c-b,d-c,e-d);
    let (p,q,r,x,y,z)=(bc-ab,cd-bc,de-cd,3.*bc-ab,bc+cd,de-3.*cd);
    let b0=1e-6+(1.0833333333333333*(p*p)+0.25*(x*x));
    let b1=1e-6+(1.0833333333333333*(q*q)+0.25*(y*y));
    let b2=1e-6+(1.0833333333333333*(r*r)+0.25*(z*z));
    let (w0,w1,w2)=(0.1/(b0*b0),0.6/(b1*b1),0.3/(b2*b2));
    s*(c+((w0*((5.*bc-2.*ab)/6.)+w1*((bc+2.*cd)/6.))+w2*((4.*cd-de)/6.))/((w0+w1)+w2))
}
fn wrap(i:isize,n:isize)->usize { (if i<0 {i+n} else if i>=n {i-n} else {i}) as usize }
fn trace1(q:&[[f64;3]], i:isize, dir:isize)->P {
    let at=|j:isize| q[j.clamp(0,q.len() as isize-1) as usize];
    let a=at(i-2*dir);let b=at(i-dir);let c=at(i);let d=at(i+dir);let e=at(i+2*dir);
    let p=prim1(std::array::from_fn(|k| weno(a[k],b[k],c[k],d[k],e[k])));
    if good(p) {p} else {prim1(c)}
}
fn face1(q:&[[f64;3]], i:isize)->P {hllc(trace1(q,i-1,1),trace1(q,i,-1))}
fn blend(b:f64,e:f64,w:f64)->f64 {if w==1. {e} else {b+w*(e-b)}}
fn stage1(base:&[[f64;3]],q:&[[f64;3]],dt:f64,w:f64,out:&mut [[f64;3]])->bool {
    let mut f=face1(q,0);
    for i in 0..q.len() {
        let r=face1(q,i as isize+1);
        out[i]=std::array::from_fn(|k| {let j=if k==2 {3} else {k}; blend(base[i][k],q[i][k]+dt*(f[j]-r[j]),w)});
        if !good(prim1(out[i])) {return false;}
        f=r;
    }
    true
}
fn sod(q:&mut Vec<[f64;3]>) {
    let n=q.len();let dx=1./(n as f64);
    let mut a=vec![[0.;3];n];let mut b=a.clone();let mut c=a.clone();
    for (i,x) in q.iter_mut().enumerate() {let (d,p)=if i<n/2 {(1.,1.)} else {(0.125,0.1)}; *x=[d,0.,p/(G-1.)];}
    for _ in 0..300 {
        let s=q.iter().fold(0.0f64,|a,&x| {let [d,u,_,p]=prim1(x);a.max(u.abs()+(G*(p/d)).sqrt())});
        let mut dt=dx*(0.45/s); let mut ok=false;
        for _ in 0..17 {
            let d=dt/dx;
            if stage1(q,q,d,1.,&mut a) && stage1(q,&a,d,0.25,&mut b) && stage1(q,&b,d,2./3.,&mut c) {ok=true;break;}
            dt*=0.5;
        }
        assert!(ok); std::mem::swap(q,&mut c);
    }
}
fn extrap(l:f64,c:f64,r:f64,s:f64)->f64 {
    let (a,b)=(c-l,r-c);
    let m=if a>0. && b>0. {a.min(b)} else if a<0. && b<0. {a.max(b)} else {0.};
    c+s*(if m==0. {0.} else {m*(2./(1.+m/(if m==a {b} else {a})))})
}
fn sample(q:&[P], n:isize, i:isize, j:usize, v:bool)->P {
    let x=wrap(i,n);let n=n as usize; prim2(q[if v {j+n*x} else {x+n*j}],v)
}
fn trace2(q:&[P],n:isize,i:isize,j:usize,v:bool,s:f64)->P {
    let l=sample(q,n,i-1,j,v);let c=sample(q,n,i,j,v);let r=sample(q,n,i+1,j,v);
    let p=std::array::from_fn(|k| extrap(l[k],c[k],r[k],s)); if good(p) {p} else {c}
}
fn face2(q:&[P],n:isize,i:isize,j:usize,v:bool)->P {
    let i=wrap(i,n) as isize; hllc(trace2(q,n,i-1,j,v,0.5),trace2(q,n,i,j,v,-0.5))
}
fn stage2(base:&[P],q:&[P],n:usize,rx:f64,ry:f64,w:f64,out:&mut [P])->bool {
    let nn=n as isize;
    for y in 0..n {
        let mut l=face2(q,nn,0,y,false);
        for x in 0..n {
            let r=face2(q,nn,x as isize+1,y,false);let b=face2(q,nn,y as isize,x,true);let t=face2(q,nn,y as isize+1,x,true);
            let j=y*n+x;
            out[j]=std::array::from_fn(|k| {let v=[0,2,1,3][k];blend(base[j][k],q[j][k]+(rx*(l[k]-r[k])+ry*(b[v]-t[v])),w)});
            if !good(prim2(out[j],false)) {return false;}
            l=r;
        }
    }
    true
}
fn vortex(q:&mut Vec<P>,n:usize) {
    let dx=10./(n as f64);let mut a=vec![[0.;4];q.len()];let mut b=a.clone();
    for (i,c) in q.iter_mut().enumerate() {
        let x=dx*((i%n) as f64+0.5)-5.;let y=dx*((i/n) as f64+0.5)-5.;
        let s=0.477464829275686*(0.5*(1.-(x*x+y*y))).exp();let t=1.-0.14285714285714285*(s*s);
        let (d,u,v,p)=(t.powf(2.5),1.-s*y,0.5+s*x,t.powf(3.5));
        let (j,k)=(d*u,d*v);*c=[d,j,k,p/(G-1.)+0.5*(u*j+v*k)];
    }
    for _ in 0..80 {
        let s=q.iter().fold(0.0f64,|a,&x| {let [d,u,v,p]=prim2(x,false);let c=(G*(p/d)).sqrt();a.max((u.abs()+c)/dx+(v.abs()+c)/dx)});
        let mut dt=0.45/s;let mut ok=false;
        for _ in 0..17 {
            let d=dt/dx;
            if stage2(q,q,n,d,d,1.,&mut a) && stage2(q,&a,n,d,d,0.5,&mut b) {ok=true;break;}
            dt*=0.5;
        }
        assert!(ok);std::mem::swap(q,&mut b);
    }
}
#[derive(Clone,Copy)]
struct Side {d:f64,u:f64,p:f64,c:f64}
fn side(d:f64,u:f64,p:f64)->Side {Side{d,u,p,c:(G*(p/d)).sqrt()}}
fn curve(p:f64,q:Side)->(f64,f64) {
    let gm=G-1.;let gp=G+1.;
    if p>q.p {
        let den=p+(gm/gp)*q.p;let w=((2./(gp*q.d))/den).sqrt();let jump=p-q.p;
        (jump*w,w*(1.-0.5*(jump/den)))
    } else {
        let x=(gm/(2.*G))*(p/q.p).ln(); let z=x.exp();
        ((2.*q.c/gm)*(if x > -0.5 {x.exp_m1()} else {z-1.}), (q.c*z)/(G*p))
    }
}
fn exact(l:Side,r:Side)->[f64;2] {
    let gm=G-1.;let a=gm/(2.*G);let du=r.u-l.u;let z=2./gm;let gap=z*(l.c+r.c)-du;
    if du==0. && l.p==r.p {return [l.p,l.u];}
    if gap<=0. {return [0.,0.5*((l.u+z*l.c)+(r.u-z*r.c))];}
    let(mut lo,mut hi)=(l.p.min(r.p),l.p.max(r.p));
    let den=l.c*(lo/l.p).powf(a)+r.c*(lo/r.p).powf(a);let mut p=lo*(((0.5*gm)*gap)/den).powf(1./a);
    let flo=(curve(lo,l).0+curve(lo,r).0)+du;
    if flo<0. {
        while (curve(hi,l).0+curve(hi,r).0)+du<0. {hi*=2.;}
        p=p.min(hi).max(lo);
    } else if flo>0. {
        hi=lo;lo=0.;p=if p>0. {p.min(hi)} else {0.5*hi};
    } else {p=lo;}
    if flo!=0. {
        for _ in 0..128 {
            let (fl,df)=curve(p,l);let (fr,dr)=curve(p,r);let f=(fl+fr)+du;
            if f==0. || hi-lo<=1e-15*p {break;}
            if f<0. {lo=p;} if f>0. {hi=p;}
            let v=p-f/(df+dr);let m=lo+0.5*(hi-lo);
            if m==lo || m==hi {break;}
            p=if v>lo && v<hi {v} else {m};
        }
    }
    [p,0.5*((l.u+r.u)+(curve(p,r).0-curve(p,l).0))]
}
fn batch(q:&mut [[f64;2]]) {
    for (i,x) in q.iter_mut().enumerate() {
        let i=i as i32;
        let l=side(0.6+((67*i)%907) as f64*0.005,((37*i)%1993-996) as f64*0.003,0.08+((23*i)%991) as f64*0.011);
        let r=side(0.9+((73*i)%911) as f64*0.004,((91*i)%2003-1001) as f64*0.003,0.12+((13*i)%983) as f64*0.009);
        *x=exact(l,r);
    }
}
fn report<const K:usize>(t:Instant,q:&[[f64;K]]) {
    print!("{:.6} ",t.elapsed().as_secs_f64()*1000.);
    for k in 0..K {
        let z=q.iter().enumerate().fold(0.,|s,(i,p)|{assert!(p[k].is_finite()); s+p[k]*((1+(13*i)%97) as f64)});
        print!("{}{}",if k==0 {""} else {":"},(z*10000./(q.len() as f64)).round() as i64);
    }
    println!();
}
fn main() {
    match env::args().nth(1).as_deref() {
        Some("sod")=>{let mut q=vec![[0.;3];2048];let t=Instant::now();sod(&mut q);report(t,&q);}
        Some("vortex")=>{let mut q=vec![[0.;4];96*96];let t=Instant::now();vortex(&mut q,96);report(t,&q);}
        Some("exact")=>{let mut q=vec![[0.;2];40000];let t=Instant::now();batch(&mut q);report(t,&q);}
        _=>std::process::exit(2),
    }
}
