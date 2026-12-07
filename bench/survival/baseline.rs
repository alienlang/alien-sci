//! Native Rust arm for the same packed sorting, Newton, and Fenwick workloads.
use std::time::Instant;

struct Data { n: usize, p: usize, t: Vec<f64>, x: Vec<f64>, e: Vec<usize>, g: Vec<usize> }
fn hash(i: usize, s: u32) -> u32 {
    let x = (i as u32).wrapping_mul(1664525).wrapping_add(s.wrapping_mul(1013904223));
    let y = (x ^ (x >> 16)).wrapping_mul(1664525);
    y ^ (y >> 13)
}
fn data(n: usize, p: usize, k: usize) -> Data {
    let t = (0..n).map(|i| if k==2 {1.+(hash(i,7)%10000) as f64/1000.}
        else {1.+(hash(i,1)%if k==0 {32768} else {6250}) as f64}).collect();
    let x = (0..n*p).map(|i| ((hash(i,4)%2048) as f64-1024.)/1024.).collect();
    Data {n,p,t,x,e:(0..n).map(|i| usize::from(hash(i,2)%5<3)).collect(),g:(0..n).map(|i|(hash(i,3)%2) as usize).collect()}
}
fn order(t: &[f64]) -> Vec<usize> {
    let n=t.len(); let mut a: Vec<_>=(0..n).collect(); let mut b=vec![0;n]; let mut w=1;
    while w<n {
        for k in (0..n).step_by(w*2) {
            let mid=(k+w).min(n); let end=(k+2*w).min(n); let (mut i,mut j)=(k,mid);
            for v in &mut b[k..end] {
                if i<mid && (j==end || t[a[i]]<=t[a[j]]) { *v=a[i]; i+=1; }
                else { *v=a[j]; j+=1; }
            }
        }
        std::mem::swap(&mut a,&mut b); w*=2;
    }
    a
}
fn tie_end(d: &Data,o: &[usize],mut i: usize) -> usize {
    let t=d.t[o[i]]; i+=1; while i<d.n&&d.t[o[i]]==t {i+=1;} i
}
fn tie_start(d: &Data,o: &[usize],mut i: usize) -> usize {
    i-=1; let t=d.t[o[i]]; while i>0&&d.t[o[i-1]]==t {i-=1;} i
}
fn curve(d: &Data) -> f64 {
    let o=order(&d.t); let (mut s,mut v,mut nr,mut i)=(1.,0.,0,0);
    while i<d.n {let end=tie_end(d,&o,i); if o[i..end].iter().any(|&id| d.e[id]>0) {nr+=1;} i=end;}
    let mut table=vec![0.;nr*7]; let mut row=0; i=0;
    while i<d.n {
        let end=tie_end(d,&o,i); let de=o[i..end].iter().map(|&k|d.e[k]).sum::<usize>();
        if de>0 {
            let n=(d.n-i) as f64; let f=de as f64/n;
            s*=1.-f; v=if de as f64==n {0.} else {v+f/(n-de as f64)};
            let (lo,hi)=if s>0.&&s<1. {
                let ls=-s.ln(); let z=ls.ln(); let w=1.959963984540054*v.sqrt()/ls;
                ((-(z+w).exp()).exp(), (-(z-w).exp()).exp())
            } else {(s,s)};
            let k=7*row;row+=1;
            table[k..k+7].copy_from_slice(&[d.t[o[i]],n,de as f64,s,s*s*v,lo,hi]);
        }
        i=end;
    }
    table.chunks_exact(7).map(|v|v[3]+v[4]+v[5]+v[6]).sum::<f64>()/nr as f64
}
fn chi1(stat: f64) -> f64 {
    let x=stat*0.5; if x==0. {return 1.;}
    let a=0.5; let pref=(a*x.ln()-x-0.5723649429247001).exp();
    if x<a+1. {
        let mut u=1./a; let mut s=u;
        for i in 1..256 { u*=x/(a+i as f64); s+=u; if u.abs()<s.abs()*2e-16 {break;} }
        return 1.-pref*s;
    }
    let mut b=x+1.-a; let mut c=1e100; let mut d=1./b; let mut h=d;
    for i in 1..256 {
        let i=i as f64; let an=-i*(i-a); b+=2.; d=an*d+b; c=b+an/c;
        if d.abs()<1e-100 { d=1e-100; } if c.abs()<1e-100 { c=1e-100; }
        d=1./d; let q=d*c; h*=q; if (q-1.).abs()<3e-16 {break;}
    }
    pref*h
}
fn logrank(d: &Data) -> f64 {
    let o=order(&d.t); let mut r=d.g.iter().map(|&x|1-x).sum::<usize>(); let (mut u,mut v,mut i)=(0.,0.,0);
    while i<d.n {
        let end=tie_end(d,&o,i); let (mut de,mut d0,mut r0)=(0,0,0);
        for &z in &o[i..end] {de+=d.e[z]; let a=1-d.g[z]; r0+=a; d0+=a*d.e[z];}
        let n=(d.n-i) as f64;
        if de>0 && (de as f64)<n {let f=r as f64/n; u+=d0 as f64-f*de as f64; v+=(de as f64*((n-de as f64)/(n-1.)))*(f*(1.-f));}
        r-=r0; i=end;
    }
    let stat=u*u/v; stat+chi1(stat)
}
fn dot(x: &[f64],b: &[f64],start: f64) -> f64 {
    x.iter().zip(b).fold(start,|s,(&a,&w)| s+a*w)
}
fn step(b: &mut [f64],g: &[f64],h: &[f64]) {
    let p=b.len(); let (mut l,mut u,mut v)=(vec![0.;p*p],vec![0.;p],vec![0.;p]);
    for i in 0..p {for j in 0..=i {
        let mut s=h[i*p+j]; for k in 0..j {s-=l[i*p+k]*l[j*p+k];}
        l[i*p+j]=if i==j {assert!(s>0.);s.sqrt()} else {s/l[j*p+j]};
    }}
    for i in 0..p {let mut z=g[i];for j in 0..i {z-=l[i*p+j]*u[j];} u[i]=z/l[i*p+i];}
    for i in (0..p).rev() {let mut z=u[i]; for j in i+1..p {z-=l[j*p+i]*v[j];} v[i]=z/l[i*p+i]; b[i]+=v[i];}
}
fn moment(a: &mut [f64],x: &[f64],w: f64) {
    let p=x.len(); a[0]+=w;
    for i in 0..p {let z=w*x[i]; a[1+i]+=z; for j in 0..=i {a[1+p+i*p+j]+=z*x[j];}}
}
fn sum(b: &[f64],a: f64) -> f64 { b.iter().enumerate().fold(a,|s,(i,&v)|s+(i+1) as f64*v) }
fn cox(d: &Data) -> f64 {
    let o=order(&d.t); let p=d.p; let lanes=1+p+p*p; let mut b=vec![0.;p]; let mut eta=vec![0.;d.n]; let mut death=vec![0.;lanes];
    for _ in 0..10 {
        let (mut g,mut h,mut risk,mut ll)=(vec![0.;p],vec![0.;p*p],vec![0.;lanes],0.);
        for (i,row) in d.x.chunks_exact(p).enumerate() {eta[i]=dot(row,&b,0.);}
        let mut shift=eta[o[d.n-1]]; let mut end=d.n;
        while end>0 {
            let beg=tie_start(d,&o,end); death.fill(0.); let mut de=0;
            let s=o[beg..end].iter().fold(shift,|m,&i|m.max(eta[i]));
            if s!=shift {let w=(shift-s).exp(); for x in &mut risk {*x*=w;} shift=s;}
            for &id in &o[beg..end] {
                let x=&d.x[id*p..(id+1)*p]; let w=(eta[id]-s).exp();
                if d.e[id]>0 {moment(&mut death,x,w); de+=1; ll+=eta[id]-s; for i in 0..p {g[i]+=x[i];}}
                else {moment(&mut risk,x,w);}
            }
            for j in 0..de {
                let f=(de-j) as f64/de as f64;
                let mix=|k:usize| risk[k]+f*death[k]; let den=mix(0); ll-=den.ln();
                for i in 0..p {
                    let x=mix(1+i)/den; g[i]-=x;
                    for k in 0..=i {h[i*p+k]+=mix(1+p+i*p+k)/den-x*(mix(1+k)/den);}
                }
            }
            for j in 0..lanes {risk[j]+=death[j];} end=beg;
        }
        for j in 0..p {ll-=0.25*b[j]*b[j]; g[j]-=0.5*b[j]; h[j*p+j]+=0.5;}
        assert!(ll.is_finite()); step(&mut b,&g,&h);
    }
    sum(&b,0.)
}
fn insert(f:&mut [usize],mut k:usize) { while k<f.len(){f[k]+=1;k+=k&k.wrapping_neg();} }
fn count(f:&[usize],mut k:usize) -> usize {let mut a=0;while k!=0{a+=f[k];k&=k-1;}a}
fn concordance(d:&Data,s:&[f64]) -> f64 {
    let o=order(s);let (mut r,mut k)=(vec![0;d.n],0);
    for i in 0..d.n {if i==0||s[o[i]]!=s[o[i-1]]{k+=1;} r[o[i]]=k;}
    let o=order(&d.t);let (mut f,mut y,mut a,mut later,mut end)=(vec![0;k+1],0,0,0,d.n);
    while end>0 {
        let beg=tie_start(d,&o,end); let mut de=0;
        for &i in &o[beg..end]{if d.e[i]==0{insert(&mut f,r[i]);later+=1;}}
        for &i in &o[beg..end]{if d.e[i]>0{y+=count(&f,r[i])+count(&f,r[i]-1);de+=1;}}
        a+=de*later;later+=de;
        for &i in &o[beg..end]{if d.e[i]>0{insert(&mut f,r[i]);}}
        end=beg;
    }
    y as f64/(2.*a as f64)
}
fn aft(d:&Data) -> f64 {
    let p=d.p;let q=p+2;let mut y:Vec<_>=d.t.iter().map(|x|x.ln()).collect(); let mut b=vec![0.;q];
    let mu=y.iter().sum::<f64>()/d.n as f64;
    let var=y.iter().map(|x|(x-mu)*(x-mu)).sum::<f64>()/d.n as f64;
    b[0]=mu+0.4; b[q-1]=var.sqrt().max(0.25).ln();
    for _ in 0..10{
        let (mut g,mut h,mut ll)=(vec![0.;q],vec![0.;q*q],0.); let r=(-b[q-1]).exp();
        for (i,x) in d.x.chunks_exact(p).enumerate() {
            let z=(y[i]-dot(x,&b[1..],b[0]))*r;let e=d.e[i] as f64;let w=z.exp();let u=e-w;let a=u-w*z;
            let (mm,ml,ss)=(r*w*r,-r*a,-z*a); ll+=e*z-w-e*(b[q-1]+y[i]);
            let feature=|k|if k==0{1.}else if k==q-1{0.}else{x[k-1]};
            for j in 0..q {
                let xj=feature(j);g[j]+=if j==q-1{-z*u-e}else{-r*u*xj};
                for k in 0..=j {let xk=feature(k);h[j*q+k]+=if j==q-1{if k==q-1{ss}else{ml*xk}}
                    else if k==q-1{ml*xj}else{mm*(xj*xk)};}
            }
        }
        assert!(ll.is_finite()); step(&mut b,&g,&h);
    }
    for (i,row) in d.x.chunks_exact(p).enumerate(){y[i]=-dot(row,&b[1..],b[0]);}
    sum(&b,concordance(d,&y))
}
fn quant(x:f64)->i64 {assert!(x.is_finite());(1e8*x+0.5).floor() as i64}
fn main() {
    let (a,b,c)=(data(200000,0,0),data(50000,12,1),data(50000,8,2));
    let t=Instant::now();let v=curve(&a)+logrank(&a);let k=t.elapsed().as_nanos();
    let u=cox(&b);let x=t.elapsed().as_nanos();let z=aft(&c);let y=t.elapsed().as_nanos();
    println!("{} {} {} {} {} {}",k,x-k,y-x,quant(v),quant(u),quant(z));
}
