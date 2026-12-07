use std::time::Instant;

#[derive(Clone, Copy, Default)]
struct Z { re: f64, im: f64 }
fn z(re: f64, im: f64) -> Z { Z {re, im} }
fn real(x: f64) -> Z { z(x, 0.) }
fn add(a: Z, b: Z) -> Z { z(a.re+b.re,a.im+b.im) }
fn sub(a: Z, b: Z) -> Z { z(a.re-b.re,a.im-b.im) }
fn scale(a: Z, x: f64) -> Z { z(a.re*x,a.im*x) }
fn mul(a: Z, b: Z) -> Z { z(a.re*b.re-a.im*b.im,a.re*b.im+a.im*b.re) }
fn mag(a: Z) -> f64 { a.re.abs().max(a.im.abs()) }
fn divz(a: Z, b: Z) -> Z {
    let m=mag(b);
    let (u,v,x,y)=(b.re/m,b.im/m,a.re/m,a.im/m);
    let q=u*u+v*v;
    z((x*u+y*v)/q,(y*u-x*v)/q)
}
fn hash(h: u32, a: Z, j: usize) -> u32 {
    let x=(a.re*100000.+0.5).floor() as i64;
    let y=(a.im*100000.+0.5).floor() as i64;
    h.wrapping_add((x*((2*j%1021+1) as i64)+y*(((2*j+1)%1021+1) as i64)) as u32)
}
fn star(a: [Z;4], b: [Z;4]) -> [Z;4] {
    let d=sub(real(1.),mul(a[3],b[0])); let (u,v)=(divz(a[2],d),divz(b[1],d));
    [add(a[0],mul(a[1],mul(b[0],u))),mul(a[1],v),mul(b[2],u),add(b[3],mul(b[2],mul(a[3],v)))]
}
fn cascade(size: usize) -> u32 {
    let mut h=0;
    for i in 0..size {
        let (a,b)=(0.04_f64*0.14,(0.3+0.0004*i as f64)*0.14);
        let (e,s,c,u)=((-2.*a).exp(),b.sin(),b.cos(),50./64.);
        let (g,f)=((1.-u)/(1.+u),4.*u/((1.+u)*(1.+u)));
        let q=z(1.-e+e*(2.*(s*s)),e*(2.*(s*c)));
        let (d,p)=(add(real(f),scale(q,g*g)),z((-a).exp()*c,-(-a).exp()*s));
        let (r,t)=(divz(scale(q,g),d),divz(scale(p,f),d));
        let base=[r,t,t,r]; let mut cur=base;
        for _ in 0..9 { cur=star(cur,base); }
        for (j,a) in cur.into_iter().enumerate() { h=hash(h,a,j); }
    }
    h
}
#[derive(Clone,Copy)]
enum Mode { Sz, Inv, Ys, Renorm }
fn convert(input: [Z;16], old: [f64;4], new: [f64;4], mode: Mode) -> [Z;16] {
    let mut a=[[Z::default();8];4];
    for i in 0..4 { for j in 0..4 {
        let p=input[4*j+i]; let id=real((i==j) as u8 as f64);
        let (x,y)=match mode {
            Mode::Sz => (sub(id,p),add(p,id)),
            Mode::Inv => (p,id),
            Mode::Ys => { let v=scale(p,old[i].sqrt()*old[j].sqrt()); (add(v,id),sub(id,v)) },
            Mode::Renorm => {
                let q=old[j].sqrt()/new[j].sqrt(); let (c,d)=(0.5*q+0.5/q,0.5*q-0.5/q);
                (add(scale(id,c),scale(p,d)),add(scale(id,d),scale(p,c)))
            }
        };
        a[i][j]=x; a[i][j+4]=y;
    } }
    let scales: [f64;4]=std::array::from_fn(|k| a.iter().fold(0.0_f64,|m,row| m.max(mag(row[k]))));
    for k in 0..4 {
        let mut p=k;
        for i in (k+1)..4 { if mag(a[i][k])>mag(a[p][k]) { p=i; } }
        assert!(mag(a[p][k])>1e-15*scales[k], "singular pivot");
        a.swap(k,p);
        let d=a[k][k];
        for j in (k+1)..8 { a[k][j]=divz(a[k][j],d); }
        for i in 0..4 { if i!=k && mag(a[i][k])!=0. {
            let m=a[i][k];
            for j in (k+1)..8 { a[i][j]=sub(a[i][j],mul(m,a[k][j])); }
        } }
    }
    let mut out=[Z::default();16];
    for i in 0..4 { for j in 0..4 {
        let v=a[j][i+4]; out[4*i+j]=if matches!(mode,Mode::Sz) { scale(v,old[i].sqrt()*old[j].sqrt()) } else { v };
    } }
    out
}
fn matrix(size: usize) -> u32 {
    let old=[40.,50.,60.,70.]; let new=[52.,43.,77.,53.];
    let mut h=0;
    for i in 0..size {
        let mut a=[Z::default();16];
        for (j,p) in a.iter_mut().enumerate() {
            let (u,v,f)=(j/4,j%4,i as f64);
            *p=z(if u==v {0.21+0.00002*f+0.025*u as f64} else {0.012*(1+(u+2*v)%5) as f64},
                 0.006*(u as f64-v as f64)+0.000003*f+0.0000007);
        }
        let b=convert(a,old,new,Mode::Sz); let y=convert(b,old,new,Mode::Inv);
        let s=convert(y,old,new,Mode::Ys); let r=convert(s,old,new,Mode::Renorm);
        for j in 0..16 { h=hash(hash(hash(hash(h,b[j],j),y[j],j),s[j],j),r[j],j); }
    }
    h
}
fn planar(w: &[f64], theta: &[f64], phi: &[f64]) -> u32 {
    let mut h=0;
    for i in 0..theta.len() {
        let s=theta[i].sin();
        let (x,y)=((std::f64::consts::TAU*0.47)*(s*phi[i].cos()-0.18),(std::f64::consts::TAU*0.52)*(s*phi[i].sin()+0.13));
        let (px,py)=(z(x.cos(),x.sin()),z(y.cos(),y.sin()));
        let (mut row,mut a)=(real(1.),real(0.));
        for j in (0..256).step_by(16) {
            let mut p=row;
            for k in 0..16 { a=add(a,scale(p,w[j+k])); p=mul(p,px); }
            row=mul(row,py);
        }
        h=hash(h,a,i);
    }
    h
}
fn main() {
    let w: Vec<_>=(0..256).map(|i| 0.8+0.005*((i*29)%71) as f64).collect();
    let theta: Vec<_>=(0..8100).map(|i| std::f64::consts::PI*((i/180) as f64/44.)).collect();
    let phi: Vec<_>=(0..8100).map(|i| std::f64::consts::TAU*((i%180) as f64/180.)).collect();
    use std::hint::black_box;
    black_box(cascade(black_box(5000))^matrix(black_box(2000))^planar(black_box(&w),&theta,&phi));
    let t=Instant::now(); let a=black_box(cascade(black_box(5000))); let t1=t.elapsed();
    let b=black_box(matrix(black_box(2000))); let t2=t.elapsed(); let c=black_box(planar(black_box(&w),&theta,&phi)); let t3=t.elapsed();
    println!("{} {} {} {a} {b} {c}",t1.as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos());
}
