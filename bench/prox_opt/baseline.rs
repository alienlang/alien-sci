use std::time::Instant;

const W: usize = 256;
const PIX: usize = W * W;
const M: usize = 256;
const K: usize = 128;
const N: usize = 262144;
const BASIS: u32 = 2166136261;

fn draw(s: &mut u64) -> f64 {
    *s = (*s * 48271 + 1) % 2147483647;
    ((*s % 2048) as i32 - 1024) as f64 / 2048.0
}
fn check(a: &[f64], mut h: u32) -> u32 {
    for &v in a {
        assert!(v.abs() < 2000.0);
        let q = (v.abs() * 1000000.0 + 0.5) as i32;
        h = (h ^ (if v < 0.0 { -q } else { q } as u32)).wrapping_mul(16777619);
    }
    h
}
fn norm(x: f64, y: f64) -> f64 {
    let (a, b) = (x.abs(), y.abs());
    let m = a.max(b);
    if m == 0.0 { return 0.0; }
    let q = a.min(b) / m;
    m * (1.0 + q*q).sqrt()
}
fn adj(p: &[f64], i: usize) -> f64 {
    let l = if i % W == 0 { 0.0 } else { p[i-1] };
    let u = if i < W { 0.0 } else { p[PIX+i-W] };
    (l+u) - (p[i]+p[PIX+i])
}
fn rof() -> u32 {
    let (tau, lam, shrink) = (0.35, 0.13, 0.9999999999999991);
    let (mut y, mut u, mut bar, mut p) = (vec![0.0;PIX],vec![0.0;PIX],vec![0.0;PIX],vec![0.0;2*PIX]);
    let mut s = 501;
    for i in 0..PIX {
        y[i] = 0.5*draw(&mut s) + if i%W>=128 { 1.0 } else { 0.0 };
        u[i] = y[i]; bar[i] = y[i];
    }
    for _ in 0..80 {
        for i in 0..PIX {
            let a = if i%W==W-1 { 0.0 } else { p[i]+tau*(bar[i+1]-bar[i]) };
            let b = if i+W>=PIX { 0.0 } else { p[PIX+i]+tau*(bar[i+W]-bar[i]) };
            let rad = shrink*lam;
            let r2 = a*a+b*b;
            let k = if r2>rad*rad { rad/r2.sqrt() } else { 1.0 };
            p[i] = k*a; p[PIX+i] = k*b;
        }
        for i in 0..PIX {
            let x = u[i] + (tau/1.35)*((y[i]-u[i])-adj(&p,i));
            bar[i] = x+(x-u[i]); u[i] = x;
        }
    }
    let (mut gap, mut c) = (0.0, 0.0);
    for i in 0..PIX {
        let a = if i%W==W-1 { 0.0 } else { u[i+1]-u[i] };
        let b = if i+W>=PIX { 0.0 } else { u[i+W]-u[i] };
        let term = lam*norm(a,b);
        let dot = a*p[i]+b*p[PIX+i];
        let e = (u[i]-y[i])+adj(&p,i);
        let v = 0.5*(e*e)+((term-dot).max(0.0)+3.552713678800501e-15*term)-c;
        let s = gap+v; c = (s-gap)-v; gap = s;
    }
    assert!(gap.is_finite());
    check(&u,BASIS)
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).fold(0.0, |s, (a,b)| s+a*b)
}
fn grad(a: &[f64], at: &[f64], x: &[f64], b: &[f64], g: &mut [f64]) {
    let mut e = [0.0;M];
    for i in 0..M { e[i] = dot(&a[i*K..(i+1)*K],x)-b[i]; }
    for j in 0..K { g[j] = dot(&at[j*M..(j+1)*M],&e); }
}
fn soft(x: f64, t: f64) -> f64 {
    let v = (x.abs()-t).max(0.0);
    if x<0.0 { -v } else { v }
}
fn lasso() -> u32 {
    let (mut a,mut at) = ([0.0;M*K],[0.0;M*K]);
    let (mut b,mut ad) = ([0.0;M],[0.0;M]);
    let (mut x,mut y,mut g,mut z,mut d) = ([0.0;K],[0.0;K],[0.0;K],[0.0;K],[0.0;K]);
    let mut s = 313;
    for i in 0..M {
        for j in 0..K {
            let v = draw(&mut s)/16.0 + if i==j { 0.25+(j%16) as f64/8.0 } else { 0.0 };
            a[i*K+j]=v; at[j*M+i]=v;
        }
    }
    for v in &mut b { *v=draw(&mut s); }
    let divisor=a.iter().fold(0.0_f64,|m,&x| m.max(x.abs()));
    for v in a.iter_mut().chain(at.iter_mut()).chain(b.iter_mut()) { *v /= divisor; }
    let penalty=(0.01/divisor)/divisor;
    grad(&a,&at,&x,&b,&mut g);
    let (mut step,mut scale,mut theta) = (0.0_f64,penalty,1.0_f64);
    for j in 0..K { let v=&at[j*M..(j+1)*M]; step=step.max(dot(v,v)); scale=scale.max(g[j].abs()); }
    step=1.0/step;
    for _ in 0..120 {
        grad(&a,&at,&y,&b,&mut g);
        loop {
            for j in 0..K { z[j]=soft(y[j]-step*g[j],step*penalty); d[j]=z[j]-y[j]; }
            for i in 0..M { ad[i]=dot(&a[i*K..(i+1)*K],&d); }
            if step*dot(&ad,&ad)<=1.000000000000002*dot(&d,&d) { break; }
            step*=0.5;
        }
        let mut rst = 0.0;
        for j in 0..K { rst+=(y[j]-z[j])*(z[j]-x[j]); }
        let (next,beta) = if rst>0.0 { (1.0,0.0) } else {
            let t = 0.5*(1.0+(1.0+4.0*(theta*theta)).sqrt()); (t,(theta-1.0)/t)
        };
        for j in 0..K { y[j]=z[j]+beta*(z[j]-x[j]); x[j]=z[j]; }
        theta=next;
    }
    grad(&a,&at,&x,&b,&mut g);
    let mut r = 0.0_f64;
    for j in 0..K { r=r.max((x[j]-soft(x[j]-step*g[j],step*penalty)).abs()); }
    assert!((r/step/scale).is_finite());
    check(&x,BASIS)
}
fn tv(y: &[f64], x: &mut [f64], l: f64) {
    let (mut start,mut k,mut km,mut kp)=(0,0,0,0);
    let (mut lo,mut hi,mut um,mut up)=(y[0]-l,y[0]+l,l,-l);
    loop {
        let take = if k==y.len()-1 {
            if um<0.0 { -1 } else if up>0.0 { 1 } else { x[start..=k].fill(lo+um/(k-start+1) as f64); return; }
        } else {
            let (a,b)=(um+(y[k+1]-lo),up+(y[k+1]-hi));
            if a< -l { -1 } else if b>l { 1 } else {
                k+=1; um=a; up=b;
                if a>=l { km=k; lo+=(a-l)/(k-start+1) as f64; um=l; }
                if b<=-l { kp=k; hi+=(b+l)/(k-start+1) as f64; up=-l; }
                0
            }
        };
        if take!=0 {
            let (end,v) = if take<0 { (km,lo) } else { (kp,hi) };
            x[start..=end].fill(v);
            start=end+1; k=start; km=start; kp=start; um=l; up=-l;
            (lo,hi)=if take<0 { (y[k],y[k]+(l+l)) } else { (y[k]-(l+l),y[k]) };
        }
    }
}
fn sift(a: &mut [f64], mut i: usize, n: usize, v: f64) {
    loop {
        let l=2*i+1;
        if l>=n { break; }
        let j=if l+1<n && a[l+1]>a[l] { l+1 } else { l };
        if a[j]<=v { break; }
        a[i]=a[j]; i=j;
    }
    a[i]=v;
}
fn simplex(y: &[f64], x: &mut [f64], r: f64) {
    let n=y.len();
    let top=y.iter().copied().fold(y[0],f64::max);
    for i in 0..n { x[i]=r.min(top-y[i])/r; }
    for i in (0..n/2).rev() { let v=x[i]; sift(x,i,n,v); }
    for i in (1..n).rev() { let v=x[i]; x[i]=x[0]; sift(x,0,i,v); }
    let (mut prev,mut spent,mut c,mut delta)=(0.0,0.0,0.0,0.0);
    for i in 1..=n {
        delta=((1.0-spent)+c)/i as f64;
        if i==n || x[i]-prev>=delta { break; }
        let v=i as f64*(x[i]-prev)-c; let s=spent+v;
        c=(s-spent)-v; spent=s; prev=x[i];
    }
    for pass in 0..2 {
        let (mut sum, mut active)=(0.0, 0);
        c=0.0;
        for i in 0..n {
            x[i]=r*((prev-(top-y[i])/r)+delta).max(0.0);
            active+=usize::from(x[i]>0.0);
            let v=x[i]/r-c; let t=sum+v; c=(t-sum)-v; sum=t;
        }
        let residual=(1.0-sum)+c;
        if pass==0 && active>0 && residual.abs()>1e-14 { delta+=residual/active as f64; }
        else { assert!(residual.abs()<1e-13); break; }
    }
}
fn chains() -> u32 {
    let (mut y,mut x)=(vec![0.0;N],vec![0.0;N]); let mut s=711;
    for (i,v) in y.iter_mut().enumerate() { *v=draw(&mut s)+if i%1024>=512 { 0.5 } else { 0.0 }; }
    tv(&y,&mut x,0.09); let h=check(&x,BASIS);
    simplex(&y,&mut x,32768.0); check(&x,h)
}
fn main() {
    let t0=Instant::now(); let a=rof(); let t1=Instant::now(); let b=lasso(); let t2=Instant::now();
    let c=chains(); let t3=Instant::now();
    println!("{} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),a,b,c);
}
