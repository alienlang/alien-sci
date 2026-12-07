//! Matched native-width power electronics baseline.
use std::hint::black_box;
use std::time::Instant;

type Mat = [f64; 25];
type Vec4 = [f64; 4];
const ZERO: Mat = [0.; 25];

#[derive(Clone, Copy)]
struct Flow { e: Mat, avg: Mat }
struct Orbit { q: f64, f: f64, peak: f64, dt: f64, x: Vec4, y: Vec4, z: Vec4, b: Flow, e: Flow }

fn mm(a: &Mat, b: &Mat, c: &Mat, d: &Mat, n: usize, s: f64) -> Mat {
    let mut w = ZERO;
    for i in 0..n { for j in 0..n {
        let mut v = 0.;
        for k in 0..n { v += a[i*n+k] * b[k*n+j]; }
        w[i*n+j] = d[i*n+j] + (c[i*n+j] + s*v);
    }}
    w
}

fn flow(m: &Mat, mut h: f64, n: usize) -> Flow {
    if h == 0. { return Flow { e: ZERO, avg: ZERO }; }
    let mut norm = (n as f64) * (h*m[..n*n].iter().fold(0_f64, |s, x| s.max(x.abs())));
    let mut scale = 0;
    while norm >= 0.125 { norm *= 0.5; h *= 0.5; scale += 1; }
    let x = m.map(|v| v*h);
    let mut f = Flow { e: x, avg: x.map(|v| 0.5*v) };
    let mut term = x;
    for j in 2..=12 {
        term = mm(&term, &x, &ZERO, &ZERO, n, 1. / j as f64);
        for (i, v) in term[..n*n].iter().enumerate() { f.e[i] += v; f.avg[i] += v * (1. / (j+1) as f64); }
    }
    for _ in 0..scale {
        f = Flow { e: mm(&f.e, &f.e, &f.e, &f.e, n, 1.),
            avg: mm(&f.avg, &f.e, &f.avg, &f.e.map(|v| 0.5*v), n, 0.5) };
    }
    f
}

fn solve(mut a: Mat, n: usize) -> Vec4 {
    let mut x = [0.; 4];
    for j in 0..n-1 {
        let mut p = j;
        for i in j+1..n-1 { if a[i*n+j].abs() > a[p*n+j].abs() { p=i; } }
        for k in j..n { a.swap(j*n+k, p*n+k); }
        for i in j+1..n-1 {
            let f = a[i*n+j]/a[j*n+j];
            for k in j+1..n { a[i*n+k] -= f*a[j*n+k]; }
        }
    }
    for i in (0..n-1).rev() {
        let mut v = -a[i*n+n-1];
        for j in i+1..n-1 { v -= a[i*n+j]*x[j]; }
        x[i] = v/a[i*n+i];
    }
    x
}

fn adv(a: &Mat, x: &Vec4, n: usize) -> Vec4 {
    let mut y = [0.; 4];
    for i in 0..n-1 {
        let mut v = x[i];
        for j in 0..n-1 { v += a[i*n+j]*x[j]; }
        y[i] = v+a[i*n+n-1];
    }
    y
}

fn orbit(a: &Flow, b: &Mat, e: &Mat, n: usize, d: f64, q: f64, fs: f64, dcm: bool) -> Orbit {
    let dt = if dcm { (1.-d-q).max(0.) } else { 0. };
    let bf = flow(b, q/fs, n);
    let ef = flow(e, dt/fs, n);
    let mut all = mm(&bf.e, &a.e, &a.e, &bf.e, n, 1.);
    if dcm {
        all = mm(&ef.e, &all, &all, &ef.e, n, 1.);
        let row = usize::from(n == 5);
        for i in 0..n { all[row*n+i] = if i<=row {1.} else {0.}; }
    }
    let x = solve(all, n);
    let y = adv(&a.e, &x, n);
    let z = adv(&bf.e, &y, n);
    let (mut end, mut peak) = (z[0],y[0]);
    if n == 5 { end += z[1]; peak += y[1]; }
    Orbit { q, f: end, peak, dt, x, y, z, b: bf, e: ef }
}

fn mean(a: &Flow, p: &Orbit, n: usize, d: f64) -> f64 {
    let mut z = p.z;
    if n == 5 { z[1] = -z[0]; } else { z[0]=0.; }
    let last = if p.dt>0. {adv(&p.e.e,&z,n)} else {p.z};
    for (x,y) in p.x[..n-1].iter().zip(last.iter()) { assert!((x-y).abs()<1e-13); }
    let k = n-2;
    d*adv(&a.avg,&p.x,n)[k]+(p.q*adv(&p.b.avg,&p.y,n)[k]+p.dt*adv(&p.e.avg,&z,n)[k])
}

fn dcm_orbit(a: &Flow, b: &Mat, e: &Mat, n: usize, d: f64, fs: f64) -> Orbit {
    let (mut lo,mut hi) = (0.,1.-d);
    let (mut fl,mut fh) = (orbit(a,b,e,n,d,lo,fs,true).f,orbit(a,b,e,n,d,hi,fs,true).f);
    for left in (0..=64).rev() {
        let g=lo+(hi-lo)*(fl/(fl-fh));
        let q=if left%4!=0 && g>lo && g<hi {g} else {lo+0.5*(hi-lo)};
        let v=orbit(a,b,e,n,d,q,fs,true);
        if v.f.abs()<=1.5e-15*v.peak.abs().max(1.) { return v; }
        if v.f>0. { lo=q;fl=v.f; } else { hi=q;fh=v.f; }
    }
    panic!("unresolved diode event");
}

fn conv(i: usize) -> f64 {
    let k=i%4;
    let n=if k==3 {5} else {3};
    let (vin,d,fs)=(5.+(i%13) as f64*0.0625,0.25+(i%131) as f64/512.,45000.+(i%19) as f64*250.);
    let r=if i/4%5==0 {240.+(i%31) as f64} else {8.+(i%23) as f64*0.25};
    let (l,c,ct)=(0.00022,0.00033,0.00015);
    let q=1.-d;
    let kk=2.*((if k==3 {l/2.} else {l})/r*fs);
    let kc=match k {0=>q,1=>d*(q*q),_=>q*q};
    let m=if kk>=kc {match k {0=>d,1=>1./q,_=>d/q}}
        else {match k {0=>2./(1.+(1.+4.*kk/(d*d)).sqrt()),1=>0.5*(1.+(1.+4.*(d*d)/kk).sqrt()),_=>d/kk.sqrt()}};
    let (inv,ic,g,u)=(1./l,1./c,-(1./c)/r,vin/l);
    let (mut a,mut b,mut e)=(ZERO,ZERO,ZERO);
    if k==3 {
        a[..20].copy_from_slice(&[0.,0.,0.,0.,u, 0.,0.,inv,0.,0.,0.,-1./ct,0.,0.,0.,0.,0.,0.,g,0.]);
        b[..20].copy_from_slice(&[0.,0.,-inv,-inv,u,0.,0.,0.,-inv,0.,1./ct,0.,0.,0.,0.,ic,ic,0.,g,0.]);
        e[..20].copy_from_slice(&[0.,0.,-1./(l+l),0.,vin/(l+l),0.,0.,1./(l+l),0.,-vin/(l+l),1./ct,0.,0.,0.,0.,0.,0.,0.,g,0.]);
    } else {
        a[..6].copy_from_slice(&[0.,if k==0 {-inv}else{0.},u,if k==0{ic}else{0.},g,0.]);
        b[..6].copy_from_slice(&[0.,-inv,if k==1{u}else{0.},ic,g,0.]);
        e[4]=g;
    }
    let f=flow(&a,d/fs,n);
    let mut p=orbit(&f,&b,&e,n,d,q,fs,false);
    let ccm=if p.f>=0. {1.} else {p=dcm_orbit(&f,&b,&e,n,d,fs);0.};
    m*vin+(2.*mean(&f,&p,n,d)+(4.*p.q+(p.x[0].abs()+ccm)))
}

fn pwm(i: usize) -> f64 {
    let (t,amp)=(std::f64::consts::TAU*((i as f64+0.25)/50000.),0.25+0.002*(i%127) as f64);
    let (a,b)=(amp*t.cos(),amp*t.sin());
    let s=a.abs().max(b.abs());
    let (x,y)=(a/s,0.8660254037844386*(b/s));
    let (v,w)=(-0.5*x+y,-0.5*x-y);
    let (hi,lo)=(x.max(v.max(w)),x.min(v.min(w)));
    let g=s.min(1./(hi-lo)); let z0=0.5*(1.-g*(hi-lo));
    let (u,j,k)=(z0+g*(x-lo),z0+g*(v-lo),z0+g*(w-lo));
    let sector=if x>=v {if v>=w {1.} else if x>=w {6.}else{5.}}else if x>=w{2.}else if v>=w{3.}else{4.};
    let (ra,rb,rc)=(u-0.5,j-0.5,k-0.5);
    let al=(2./3.)*ra-((1./3.)*rb+(1./3.)*rc);
    let be=0.5773502691896258*rb-0.5773502691896258*rc;
    let z=(1./3.)*ra+(1./3.)*rb+(1./3.)*rc;
    let (co,si)=((0.2+0.5*t).cos(),(0.2+0.5*t).sin());
    let (d,q)=(co*al+si*be,co*be-si*al);
    let (ial,ibe)=(co*d-si*q,co*q+si*d);
    let back=z-0.5*ial+0.8660254037844386*ibe;
    let (ba,bc)=(z+ial,z-0.5*ial-0.8660254037844386*ibe);
    assert!((al-a).abs()<1e-14&&(be-b).abs()<1e-14&&(back-rb).abs()<1e-14&&(ba-ra).abs()<1e-14&&(bc-rc).abs()<1e-14);
    u+2.*j+3.*k+0.08*sector+0.3*d+0.7*q+0.03*back
}

fn hyp(x:f64,y:f64)->f64 {
    let (a,b)=(x.abs(),y.abs()); let h=a.max(b);
    if h==0. {0.} else {let r=a.min(b)/h;h*(1.+r*r).sqrt()}
}
fn volt(w:f64,d:f64,q:f64)->f64 {hyp(0.12*d-w*(0.008*q),0.12*q+w*(0.004*d+0.09))}
fn cq(d:f64)->f64 {(30.-d.abs()).max(0.).sqrt()*(30.+d.abs()).sqrt()}
fn fac(d:f64)->f64 {0.09+(0.004-0.008)*d}
fn avail(w:f64,d:f64)->f64 {
    let (v,s)=(volt(w,d,0.),hyp(0.12,w*0.008));
    let j=((0.12/s)*(w*fac(d).abs()))/50.;
    let gap=(((50.-v)/50.)*(1.+v/50.)).max(0.);
    let root=j+hyp(j,gap.sqrt());
    if gap>0. {cq(d).min((gap/root)*(50./s))} else {0.}
}
fn obj(w:f64,d:f64)->f64 {fac(d).abs()*avail(w,d)}
fn golden(w:f64,mut a:f64,mut b:f64)->f64 {
    let (lo,hi)=(0.3819660112501051,0.6180339887498949);
    let (mut c,mut d)=(a+lo*(b-a),a+hi*(b-a)); let (mut fc,mut fd)=(obj(w,c),obj(w,d));
    for _ in 0..80 {
        if a==b||c==d {break;}
        if fc<fd {a=c;c=d;fc=fd;d=a+hi*(b-a);fd=obj(w,d);} else {b=d;d=c;fd=fc;c=a+lo*(b-a);fc=obj(w,c);}
    }
    if fc>fd {c} else {d}
}
fn envelope(w:f64)->(f64,f64) {
    let s=((0.004-0.008)*30.)/0.09;
    let mut d=30.*((2.*s)/(1.+hyp(1.,2.8284271247461903*s)));
    let q=cq(d);
    if volt(w,d,q)<=50. {return (d,q);}
    let (ws,wf)=(w*0.004,w*0.09);let k=hyp(0.12,ws);
    let (bottom,center)=(wf*(0.12/k),(wf/k)*(-ws/k));
    let rad=(50./k)*(((50.-bottom)/50.)*(1.+bottom/50.)).sqrt();
    let (a,b,z)=((-30_f64).max(center-rad),30_f64.min(center+rad),-0.09/(0.004-0.008));
    d=if z>a&&z<b {let x=golden(w,a,z);let y=golden(w,z,b);if obj(w,x)>obj(w,y){x}else{y}} else {golden(w,a,b)};
    (d,if fac(d)<0. {-avail(w,d)}else{avail(w,d)})
}
fn mtpa(goal:f64)->(f64,f64) {
    let (dl,base)=(0.004-0.008,(goal/6.)/0.09);let a=((dl/0.09)*base).abs();
    let (mut lo,mut hi,mut y)=(0.,if a<1. {a*a}else{a.sqrt()},0.);
    for i in (0..=86).rev() {
        y=lo+0.5*(hi-lo);let z=1.+y;
        if i==0||y==lo||y==hi {break;}
        if y.sqrt()*(z*z.sqrt())<a {lo=y;}else{hi=y;}
    }
    let q=base/(1.+y);
    (((dl*q)*q)/(0.09*(1.+y)),q)
}
fn motor(i:usize)->f64 {
    let (s,goal)=((i%503) as f64,1.+(i%119) as f64*0.09375);
    let w=4.*s;let (d0,q0)=mtpa(goal);let (d,q)=envelope(w);
    let (t,amps,v)=(6.*q*fac(d),hyp(d,q),volt(w,d,q));
    assert!((6.*q0*fac(d0)-goal).abs()<=1e-13&&amps<=30.0000000000001&&v<=50.0000000000001);
    let (p,loss)=(t*s,(1.5*0.12)*(amps*amps));
    q0-0.5*d0+t+0.2*q+0.3*(p/(p+loss))
}
fn sweep(f:fn(usize)->f64,n:usize)->u32 {
    let mut s=0_u32;
    for i in 0..n {s=s.wrapping_add(((1+i%1021) as u32).wrapping_mul((f(i)*10000.+0.123456789) as u32));}
    s
}
fn main() {
    let a0=black_box(sweep(conv,20000));let b0=black_box(sweep(pwm,50000));let c0=black_box(sweep(motor,15000));
    let start=Instant::now();let a=black_box(sweep(conv,20000));let d1=start.elapsed();
    let start=Instant::now();let b=black_box(sweep(pwm,50000));let d2=start.elapsed();
    let start=Instant::now();let c=black_box(sweep(motor,15000));let d3=start.elapsed();
    assert_eq!((a,b,c),(a0,b0,c0));println!("{} {} {} {} {} {}",d1.as_nanos(),d2.as_nanos(),d3.as_nanos(),a,b,c);
}
