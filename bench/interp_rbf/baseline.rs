//! Matched Rust reference using contiguous binary64 slices.
use std::time::Instant;

fn axis(n: usize) -> Vec<f64> {
    (0..n).map(|i| (i as f64 + (i % 7) as f64 / 16.0) / (n - 1) as f64).collect()
}
fn secants(x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let h: Vec<_> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let s = y.windows(2).zip(&h).map(|(w, u)| (w[1] - w[0]) / u).collect();
    (h, s)
}
fn sign(x: f64) -> i32 { (x > 0.0) as i32 - (x < 0.0) as i32 }
fn end_slope(a: f64, b: f64, m: f64, n: f64) -> f64 {
    let d = ((2.0*a+b)*m-a*n)/(a+b);
    if sign(d) != sign(m) { 0.0 }
    else if sign(m) != sign(n) && d.abs() > 3.0*m.abs() { 3.0*m }
    else { d }
}
fn slopes(x: &[f64], y: &[f64], shape: bool) -> Vec<f64> {
    let n = x.len();
    let (h, s) = secants(x, y);
    let mut d = vec![0.0; n];
    if shape {
        d[0] = end_slope(h[0], h[1], s[0], s[1]);
        d[n-1] = end_slope(h[n-2], h[n-3], s[n-2], s[n-3]);
        for i in 1..n-1 {
            let (a,b) = (s[i-1],s[i]);
            if a != 0.0 && b != 0.0 && sign(a) == sign(b) {
                let (w1,w2) = (2.0*h[i]+h[i-1],h[i]+2.0*h[i-1]);
                d[i] = 1.0/((w1/a+w2/b)/(w1+w2));
            }
        }
        return d;
    }
    let (mut lo,mut di,mut hi) = (vec![0.0;n],vec![0.0;n],vec![0.0;n]);
    for i in 1..n-1 {
        (lo[i],hi[i],di[i]) = (h[i],h[i-1],2.0*(h[i-1]+h[i]));
        d[i] = 3.0*(h[i]*s[i-1]+h[i-1]*s[i]);
    }
    let (u,v,a,b) = (x[2]-x[0],x[n-1]-x[n-3],h[n-2],h[n-3]);
    (hi[0],di[0]) = (u,h[1]);
    d[0] = ((h[0]+2.0*u)/u*h[1])*s[0]+(h[0]/u*h[0])*s[1];
    (lo[n-1],di[n-1]) = (v,b);
    d[n-1] = (a/v*a)*s[n-3]+((2.0*v+a)/v*b)*s[n-2];
    for i in 1..n {
        let w = lo[i]/di[i-1];
        di[i] -= w*hi[i-1];
        d[i] -= w*d[i-1];
    }
    d[n-1] /= di[n-1];
    for i in (0..n-1).rev() { d[i] = (d[i]-hi[i]*d[i+1])/di[i]; }
    d
}
fn coefficients(x: &[f64], y: &[f64], shape: bool) -> Vec<f64> {
    let d = slopes(x,y,shape);
    let (h,s) = secants(x,y);
    let mut c = vec![0.0;4*h.len()];
    for (i,row) in c.chunks_exact_mut(4).enumerate() {
        let t=(d[i]+d[i+1]-2.0*s[i])/h[i];
        row.copy_from_slice(&[t/h[i],(s[i]-d[i])/h[i]-t,d[i],y[i]]);
    }
    c
}
fn bracket(x: &[f64], q: f64, k: usize) -> usize {
    if q < x[k+1] && q >= x[k] { return k; }
    if k < x.len()-2 && q >= x[k+1] && q < x[k+2] { return k+1; }
    let (mut lo, mut hi) = (0,x.len()-2);
    while lo < hi {
        let m = lo+(hi-lo).div_ceil(2);
        if x[m] > q { hi=m-1; } else { lo=m; }
    }
    lo
}
fn spline(x: &[f64], c: &[f64], q: &[f64]) -> Vec<f64> {
    let mut k=0;
    q.iter().map(|&v| { k=bracket(x,v,k); let s=v-x[k]; let a=&c[4*k..4*k+4];
        ((a[0]*s+a[1])*s+a[2])*s+a[3]
    }).collect()
}
fn fields(x: &[f64], src: &[f64], stride: usize, dst: &mut [f64]) {
    let n=x.len();
    let mut line=vec![0.0;n];
    for i in 0..n {
        let base=(i/stride)*n*stride+i%stride;
        for (j,v) in line.iter_mut().enumerate() { *v=src[base+j*stride]; }
        for (j,v) in slopes(x,&line,false).into_iter().enumerate() { dst[base+j*stride]=v; }
    }
}
fn basis(x: &[f64], i: usize, q: f64) -> ([f64;4],[f64;4]) {
    let h=x[i+1]-x[i]; let t=(q-x[i])/h; let (u,tt)=(1.0-t,t*t);
    let (uu,v)=(u*u,6.0*(t*u)/h);
    ([(1.0+2.0*t)*uu,h*(t*uu),tt*(3.0-2.0*t),h*(tt*(t-1.0))],[-v,u*(1.0-3.0*t),v,t*(3.0*t-2.0)])
}
fn mix(w: &[f64;4], a: f64, b: f64, c: f64, d: f64) -> f64 {
    (w[0]*a+w[2]*c)+(w[1]*b+w[3]*d)
}
fn y_mix(f: [&[f64];4], m: usize, i: usize, w: &[f64;4]) -> f64 {
    let (a,b)=(f[m],f[m+2]);
    mix(w,a[i],b[i],a[i+1],b[i+1])
}
fn grid(x: &[f64], z: &[f64], q: &[f64]) -> Vec<f64> {
    let (n,n2)=(x.len(),z.len());
    let mut slab=vec![0.0;4*n2];
    let (f0,rest)=slab.split_at_mut(n2);
    let (f1,rest)=rest.split_at_mut(n2);
    let (f2,f3)=rest.split_at_mut(n2);
    f0.copy_from_slice(z);
    fields(x,f0,n,f1); fields(x,f0,1,f2); fields(x,f1,1,f3);
    let f: [&[f64];4]=[f0,f1,f2,f3];
    let mut out=vec![0.0;2*q.len()];
    for (p,r) in q.chunks_exact(2).zip(out.chunks_exact_mut(4)) {
        let (a,b)=(bracket(x,p[0],0),bracket(x,p[1],0));
        let (u,du)=basis(x,a,p[0]); let (v,dv)=basis(x,b,p[1]);
        let (i,j)=(a*n+b,(a+1)*n+b);
        let (a0,a1,b0,b1)=(y_mix(f,0,i,&v),y_mix(f,1,i,&v),y_mix(f,0,j,&v),y_mix(f,1,j,&v));
        let (c0,c1,d0,d1)=(y_mix(f,0,i,&dv),y_mix(f,1,i,&dv),y_mix(f,0,j,&dv),y_mix(f,1,j,&dv));
        r.copy_from_slice(&[mix(&u,a0,a1,b0,b1),mix(&du,a0,a1,b0,b1),mix(&u,c0,c1,d0,d1),mix(&du,c0,c1,d0,d1)]);
    }
    out
}
fn kernel(x: &[f64], y: &[f64], cubic: bool) -> f64 {
    let (a,b,c)=(x[0]-y[0],x[1]-y[1],x[2]-y[2]); let d=(a*a+b*b)+c*c;
    if d==0.0 { 0.0 } else if cubic { d*d.sqrt() } else { (0.5*d)*d.ln() }
}
fn lu(a: &mut [f64], m: usize) -> Vec<f64> {
    let w=m+1;
    for row in a.chunks_exact_mut(w) {
        let max=row[..m].iter().fold(0.0_f64,|s,x| s.max(x.abs()));
        for x in row { *x/=max; }
    }
    for j in 0..m {
        let (b,mut p)=(j*w,j*w);
        for i in j+1..m { if a[w*i+j].abs()>a[p+j].abs() { p=w*i; } }
        assert!(a[p+j].abs()>1.4210854715202004e-14,"singular matrix");
        if p!=b { for k in j..=m { a.swap(p+k,b+k); } }
        let (top,below)=a.split_at_mut((j+1)*w);
        let row=&top[b..b+w];
        for r in below.chunks_exact_mut(w) {
            let f=r[j]/row[j];
            if f!=0.0 {
                for (x,y) in r[j+1..].iter_mut().zip(&row[j+1..]) { *x-=f*y; }
            }
        }
    }
    let mut x=vec![0.0;m];
    for i in (0..m).rev() {
        let r=&a[i*w..(i+1)*w];
        let v=r[i+1..m].iter().zip(&x[i+1..]).fold(r[m],|s,(u,t)| s-u*t);
        x[i]=v/r[i];
    }
    x
}
fn mono(x: &[f64], f: &[f64;6], j: usize) -> f64 {
    if j==0 { 1.0 } else { let k=3-j; (x[k]-f[k])/f[k+3] }
}
fn fit(x: &[f64], y: &[f64], cubic: bool) -> ([f64;6],Vec<f64>) {
    let n=y.len(); let m=n+4; let w=m+1;
    let (mut f,mut a)=([0.0;6], vec![0.0;m*w]);
    for j in 0..3 {
        let (mut lo,mut hi)=(x[j],x[j]);
        for row in x.chunks_exact(3).skip(1) { lo=lo.min(row[j]); hi=hi.max(row[j]); }
        f[j]=0.5*lo+0.5*hi; f[j+3]=(f[j]-lo).max(hi-f[j]);
    }
    for (i,row) in x.chunks_exact(3).enumerate() {
        for (j,r) in x.chunks_exact(3).enumerate() { a[i*w+j]=kernel(row,r,cubic); }
        a[i*w+i]+=0.001;
        for j in 0..4 { let v=mono(row,&f,j); a[i*w+n+j]=v; a[(n+j)*w+i]=v; }
        a[i*w+m]=y[i];
    }
    let mut scale = a.chunks_exact(w).take(n)
        .flat_map(|row| &row[..n]).fold(0.0_f64, |s, x| s.max(x.abs()));
    if scale == 0.0 { scale = 1.0; }
    if scale != 1.0 {
        for row in a.chunks_exact_mut(w).take(n) {
            for v in &mut row[..n] { *v /= scale; }
        }
    }
    let mut c = lu(&mut a,m);
    if scale != 1.0 { for v in &mut c[..n] { *v /= scale; } }
    (f,c)
}
fn predict(x: &[f64], q: &[f64], m: &([f64;6],Vec<f64>), cubic: bool) -> Vec<f64> {
    let (f,c)=m; let n=c.len()-4;
    q.chunks_exact(3).map(|p| {
        let mut v=x.chunks_exact(3).zip(&c[..n]).fold(0.0,|s,(row,w)| s+kernel(row,p,cubic)*w);
        for j in 0..4 { v+=mono(p,f,j)*c[n+j]; }
        v
    }).collect()
}
fn cloud(n: usize,bias: usize) -> Vec<f64> {
    (bias..bias+n).flat_map(|i| [(313*i%1021) as f64/1024.0,(593*i%1023) as f64/1024.0,
                               (479*i%1019) as f64/1024.0]).collect()
}
fn hash(x: &[f64], h: u32) -> u32 {
    x.iter().fold(h,|h,&v| {
        assert!(v.is_finite());
        h.wrapping_mul(65599).wrapping_add((1000.0*v).round() as i32 as u32)&2147483647
    })
}
fn main() {
    let x=axis(10000);
    let y: Vec<_>=(0..10000).map(|i| (i*29%101-50) as f64/64.0).collect();
    let q: Vec<_>=(0..200000).map(|i| (i as f64+0.25)/200000.0).collect();
    let t=Instant::now();
    let cn=coefficients(&x,&y,false); let cp=coefficients(&x,&y,true);
    let u=spline(&x,&cn,&q); let v=spline(&x,&cp,&q);
    let t1=t.elapsed().as_nanos(); let h1=hash(&v,hash(&u,1729));

    let ax=axis(128);
    let z: Vec<_>=(0..128).flat_map(|i| (0..128).map(move |j| ((i*(i+29)+j*(3*j+7*i+11))%997-498) as f64/512.0)).collect();
    let uv: Vec<_>=(0_u64..100000).flat_map(|i| [( (i*38137%131071) as f64+0.25)/131071.0,
                                               ((i*19843%131071) as f64+0.5)/131071.0]).collect();
    let t=Instant::now(); let g=grid(&ax,&z,&uv);
    let t2=t.elapsed().as_nanos(); let h2=hash(&g,1729);

    let x=cloud(400,0); let q=cloud(20000,751);
    let y: Vec<_>=x.chunks_exact(3).map(|p| p[0]*p[1]+p[2]*(0.25*p[2]-0.75*p[1])).collect();
    let t=Instant::now();
    let m0=fit(&x,&y,false); let m1=fit(&x,&y,true);
    let r0=predict(&x,&q,&m0,false); let r1=predict(&x,&q,&m1,true);
    let t3=t.elapsed().as_nanos(); let h3=hash(&r1,hash(&r0,1729));
    println!("{t1} {t2} {t3} {h1} {h2} {h3}");
}
