//! Native binary64 reference for the geotech comparison. No external crates.
use std::env;
use std::time::Instant;
const NS: usize = 30;
const NC: usize = 128;
const KH: f64 = 0.025;
#[derive(Clone, Copy, Default)]
struct Slice { s: f64, c: f64, w: f64, u: f64, cl: f64, t: f64, d: f64 }
type Pair = (f64, f64);
const BAD: Pair = (f64::NAN, f64::NAN);
fn sq(x: f64) -> f64 {x*x}
fn ground(x:f64) -> f64 { if x<=0.0 {10.0} else if x>=20.0 {0.0} else {10.0-0.5*x} }
fn build(x0:f64,x1:f64,sag:f64) -> Option<[Slice; NS]> {
    let (y0,dx)=(ground(x0),x1-x0);
    let dy=ground(x1)-y0;
    let le=dx*(1.0+sq(dy/dx)).sqrt();
    let t=sag/le; let h=0.125/t-0.5*t; let rr=h+t;
    let (r,ux,uy)=(le*rr,dx/le,dy/le);
    let (c0,c1,cx)=((h*ux+0.5*uy)/rr,(h*ux-0.5*uy)/rr,0.5*dx-h*dy);
    let (u0,width)=(-cx/r,dx/NS as f64);
    let bed=|x: f64| { let d=x-x0; let u=(d-cx)/r; y0+d*((u0+u)/(c0+((1.0-u)*(1.0+u)).sqrt())) };
    if !(c0>1e-8 && c1>1e-8 && u0.abs()<1.0 && 10.0>bed(0.0) && 0.0>bed(20.0)) {return None;}
    let mut a=[Slice::default(); NS];
    let tau=0.4487989505128276f64.tan();
    for (i,slot) in a.iter_mut().enumerate() {
        let x=x0+width*(i as f64+0.5);
        let u=((x-x0)-cx)/r; let c=((1.0-u)*(1.0+u)).sqrt();
        let ht=ground(x)-bed(x); let w=(20.0*ht)*width;
        if !(c>0.0 && w>0.0) {return None;}
        *slot=Slice{s:-u,c,w,u:0.15*(w/c),cl:10.0*(width/c),t:tau,d:c-(0.5*ht)/r};
    }
    Some(a)
}
fn scalar(a:&[Slice;NS],f:f64)->Pair {
    let (mut s,mut d)=(0.0,0.0);
    for x in a {
        let b=f*x.c+x.t*x.s;
        if !(b>f*1e-14) {return BAD;}
        let net=x.w-x.u*x.c;
        let (q,rate)=if f*net-x.cl*x.s>0.0 {((x.cl*x.c+net*x.t)/b,x.c/b)} else {(x.cl/f,1.0/f)};
        s+=q; d+=q*rate;
    }
    (s,d)
}
fn bishop(a:&[Slice;NS])->Pair {
    let (mut w,mut d,mut ord,mut p)=(0.0,0.0,0.0,0.0f64);
    for x in a {
        let h=KH*x.w;
        w+=x.w; d+=x.w*x.s+h*x.d; ord+=x.cl+x.t*((x.w*x.c-h*x.s)-x.u).max(0.0);
        p=p.max((-x.t*x.s)/(x.c-1e-13));
    }
    if !(d>0.0) {return (0.0,w);}
    let seed=ord/d; let mut lo=1e-65f64.max(p);
    let mut hi=1.0f64.max((2.0*lo).max(seed));
    if !(scalar(a,lo).0>d) {return (0.0,w);}
    for _ in 0..64 {if !(scalar(a,hi).0>d) {break;} hi*=2.0;}
    let mut x=if seed>lo && seed<hi {seed} else {lo+0.5*(hi-lo)};
    for _ in 0..=72 {
        let (q,j)=scalar(a,x); let f=d-q;
        if f.abs()<=d*2e-15 {return (x,w);}
        if f<0.0 {lo=x;} else {hi=x;}
        let mut y=x-f/j;
        if !(j>0.0 && y>lo && y<hi) {y=lo+0.5*(hi-lo);}
        if y==x {break;} x=y;
    }
    (0.0,w)
}
fn sweep(a:&[Slice;NS],f:f64,l:f64,w:f64)->Pair {
    if !(f>0.0 && f.is_finite() && l.abs()<=4.0) {return BAD;}
    let (mut e,mut m)=(0.0,0.0);
    for x in a {
        let h=KH*x.w;
        let contact=(x.w+l*h)-(x.u*(x.c-l*x.s)+(x.cl/f)*(x.s+l*x.c));
        let (tp,k)=if contact>0.0 {(x.t/f,(x.cl-x.u*x.t)/f)} else {(0.0,x.cl/f)};
        let (aa,b)=(x.s-tp*x.c,x.c+tp*x.s);
        let den=b-aa*l;
        if !(den>1e-14 && b>1e-14) {return BAD;}
        let en=((e*den+(b*h+aa*x.w))-k)/den;
        let n=((x.w-k*x.s)-e*l+en*l)/b;
        m+=(k+tp*n)-(x.w*x.s+h*x.d); e=en;
    }
    (e/w,m/w)
}
fn norm((f,m):Pair)->f64 { if f.is_nan() || m.is_nan() {f64::INFINITY} else {f.abs().max(m.abs())} }
fn mp(a:&[Slice;NS],mut f:f64,w:f64)->f64 {
    let mut l=0.0; let mut res=sweep(a,f,l,w);
    for _ in 0..=36 {
        let err=norm(res);
        if err<=2e-14 {return f;}
        let (hf,hl)=(1e-5*f,if l>=0.0 {-1e-5} else {1e-5});
        let (s,t)=(sweep(a,f+hf,l,w),sweep(a,f,l+hl,w));
        let (aa,b,c,d)=((s.0-res.0)/hf,(t.0-res.0)/hl,(s.1-res.1)/hf,(t.1-res.1)/hl);
        let det=aa*d-b*c;
        let (df,dl)=((b*res.1-d*res.0)/det,(c*res.0-aa*res.1)/det);
        let mut step=1.0; let mut moved=false;
        for _ in 0..=14 {
            let (x,y)=(f+step*df,l+step*dl); let q=sweep(a,x,y,w);
            if norm(q)<err {f=x; l=y; res=q; moved=true; break;}
            step*=0.5;
        }
        if !moved {break;}
    }
    0.0
}
fn hash(h:u32,x:f64,scale:f64)->u32 { h.wrapping_mul(257).wrapping_add((x*scale+0.5) as u32) }
fn slope()->u32 {
    let mut best=[f64::INFINITY;2];
    for (method,out) in best.iter_mut().enumerate() {
        for i in 0..500 {
            let (s,t,u)=((i%10) as f64/9.0,((i/10)%10) as f64/9.0,(i/100) as f64/4.0);
            let Some(a)=build((1.0-s)*-6.0+s*-2.0,(1.0-t)*22.0+t*26.0,(1.0-u)*4.0+u*6.0) else {continue;};
            let (mut f,w)=bishop(&a);
            if method!=0 && f>0.0 {f=mp(&a,f,w);}
            if f>0.0 && f<*out {*out=f;}
        }
    }
    assert!(best[0].is_finite() && best[1].is_finite());
    hash(hash(0,best[0],1e8),best[1],1e8)
}
fn corner(a:f64,b:f64,z:f64)->f64 {
    if a==0.0 || b==0.0 {return 0.0;}
    let (hi,lo)=(a.max(b),a.min(b)); let s=hi.max(z);
    let (x,y,w)=(hi/s,lo/s,z/s);
    let r=(sq(x)+(sq(y)+sq(w))).sqrt(); let (d,e)=(x/r,y/r);
    let (sl,sh)=(lo.max(z),hi.max(z)); let (pl,ql,ph,qh)=(lo/sl,z/sl,hi/sh,z/sh);
    let (t1,t2)=(d*((pl*ql)/(sq(pl)+sq(ql))),e*((ph*qh)/(sq(ph)+sq(qh))));
    0.15915494309189535*((d*pl).atan2(ql)+(t1+t2))
}
fn orient(x:f64,y:f64)->f64 {
    let k=corner(x.abs(),y.abs(),2.5);
    if (x<0.0)==(y<0.0) {k} else {-k}
}
fn stress()->u32 {
    let mut h=0;
    for i in 0..4096 {
        let (x,y)=(-2.0+(i%64) as f64*0.15625,-2.0+(i/64) as f64*0.15625);
        let mut sum=0.0;
        for j in 0..16 {
            let (a,b)=(1.75*(j%4) as f64-x,1.5*(j/4) as f64-y);
            let (c,d)=(a+1.25,b+0.875);
            sum+=(40+j) as f64*((orient(c,d)-orient(c,b))-(orient(a,d)-orient(a,b)));
        }
        h=hash(h,sum,1e5);
    }
    h
}
fn load(i: usize)->f64 {1.0+0.001*i.min(500-i) as f64}
fn column()->u32 {
    let (mut q,mut g,mut p,mut k)=([0.0;NC],[0.0;NC+1],[0.0;NC],[0.0;NC]);
    let (mut m,mut z,mut w)=([0.0;NC],[0.0;NC],[0.0;NC]);
    let fac=0.5*((0.000125/0.0078125)/0.0078125);
    let mut anchor=-1.0;
    for i in 0..NC {
        (p[i],k[i])=if i<48 {(1.0,0.5f64)} else if i<96 {(1.5,0.875)} else {(0.75,0.25)};
    }
    g[0]=fac*(2.0*k[0]);
    for i in 1..NC { let (l,h)=(k[i-1].min(k[i]),k[i-1].max(k[i])); g[i]=fac*(l/(0.5+0.5*(l/h))); }
    for t in 1..=500 {
        let src=(load(t-1)+anchor)-(load(t)-anchor);
        let mut margin=1.0; let mut last=0.0;
        for i in 0..NC {
            let (a,b)=(g[i]/p[i],g[i+1]/p[i]); let base=1.0+a*margin; let den=base+b;
            last=((src+2.0*q[i])+a*last)/den; margin=base/den; z[i]=last; m[i]=b/den;
        }
        last=0.0;
        for i in (0..NC).rev() {last=z[i]+m[i]*last; w[i]=last;}
        let (mut acc,mut corr)=(0.0,0.0);
        for i in 0..NC {let y=p[i]*(w[i]-(src+2.0*q[i]))-corr; let s=acc+y; corr=(s-acc)-y; acc=s; q[i]=w[i]-q[i];}
        let flux=-g[0]*w[0];
        assert!((acc-flux).abs()<=1e-9*1.0f64.max(acc.abs().max(flux.abs())));
        anchor=-anchor;
    }
    q.into_iter().fold(0, |h,d| hash(h,(load(500)+anchor)+d,1e8))
}
fn main() {
    let which=env::args().nth(1).unwrap_or_default();
    let (run,count,loops):(fn()->u32,usize,u128)=match which.as_str() {
        "slope" => (slope,15000,10), "stress" => (stress,65536,10), "column" => (column,64000,20),
        _ => std::process::exit(2),
    };
    let expected=std::hint::black_box(run());
    let start=Instant::now();
    for _ in 0..loops {assert_eq!(std::hint::black_box(run()),expected);}
    println!("CHECK {expected} {count} {}",start.elapsed().as_nanos()/loops);
}
