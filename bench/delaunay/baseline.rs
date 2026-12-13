//! Radial sweep, chained half-edge walks and clipped-cell Lloyd reference.
#[allow(dead_code)]
mod geo {
    include!("../geo/geo_bench.rs");
    pub fn mesh(p: &[f64]) -> (Vec<i32>, Vec<i32>) { delaunay_mesh(p) }
}
use geo::mesh;
use std::time::Instant;

#[derive(Clone, Copy)]
struct Pt(f64, f64);
impl Pt {
    fn at(p: &[f64], i: usize) -> Self { Self(p[2*i], p[2*i+1]) }
    fn sub(self, b: Self) -> Self { Self(self.0-b.0, self.1-b.1) }
    fn dot(self, b: Self) -> f64 { self.0*b.0+self.1*b.1 }
    fn cross(self, b: Self) -> f64 { self.0*b.1-self.1*b.0 }
}
fn quad(a: f64, b: f64) -> f64 { (a*a+a*b)+b*b }
fn quant(a: f64) -> i64 { (a*1e12+0.5).floor() as i64 }
fn after(j: usize) -> usize { if j%3==2 {j-2} else {j+1} }
fn cloud(n: usize, mut s: u32) -> Vec<f64> {
    (0..2*n).map(|_| {s=s.wrapping_mul(1664525).wrapping_add(1013904223); f64::from(s)/4294967296.0}).collect()
}
fn fingerprint(f: &[i32]) -> u32 {
    let (x,y,z)=(f[0] as u32,f[1] as u32,f[2] as u32);
    let (a,c)=(x.min(y).min(z),x.max(y).max(z));let b=x+y+z-a-c;
    a.wrapping_mul(2654435761).wrapping_add(b.wrapping_mul(2246822519)).wrapping_add(c.wrapping_mul(3266489917))
}
fn locate(p: &[f64], f: &[i32], h: &[i32], q: &[f64], out: &mut [i32]) {
    let mut start=0i32;
    for (i, slot) in out.iter_mut().enumerate() {
        let x=Pt::at(q,i);let mut e=start;let mut remaining=f.len()/3;
        if e>=0 {
            assert!(remaining>0);remaining-=1;
            let j=e as usize;
            let v0=Pt::at(p,f[j] as usize).sub(x);
            let v1=Pt::at(p,f[j+1] as usize).sub(x);
            let v2=Pt::at(p,f[j+2] as usize).sub(x);
            let (mut side, mut ax, mut bx) = if v0.cross(v1)<0.0 {(j as i32,v0,v1)}
                else if v1.cross(v2)<0.0 {((j+1) as i32,v1,v2)}
                else if v2.cross(v0)<0.0 {((j+2) as i32,v2,v0)}
                else {(-1,v0,v1)};
            while side>=0 {
                let entry=h[side as usize];
                if entry<0 { e=-1; break; }
                assert!(remaining>0);remaining-=1;
                let r=entry%3; e=entry-r;
                let eu=e as usize;
                let w=if r==0 {eu+2} else if r==1 {eu} else {eu+1};
                let cx=Pt::at(p,f[w] as usize).sub(x);
                if r==0 {
                    if ax.cross(cx)<0.0 { side=e+1; bx=cx; }
                    else if cx.cross(bx)<0.0 { side=e+2; ax=cx; }
                    else { side=-1; }
                } else if r==1 {
                    if cx.cross(bx)<0.0 { side=e; ax=cx; }
                    else if ax.cross(cx)<0.0 { side=e+2; bx=cx; }
                    else { side=-1; }
                } else {
                    if ax.cross(cx)<0.0 { side=e; bx=cx; }
                    else if cx.cross(bx)<0.0 { side=e+1; ax=cx; }
                    else { side=-1; }
                }
            }
        }
        *slot=e;if e>=0 {start=e;}
    }
}
fn clip(p: &[Pt], out: &mut Vec<Pt>, m: Pt) {
    out.clear();let k=m.dot(m)/2.0;
    let mut a=*p.last().expect("empty cell");let mut sa=a.dot(m)-k;
    for &b in p {
        let sb=b.dot(m)-k;
        if (sa>0.0)!=(sb>0.0) { let v=sa/(sa-sb);out.push(Pt(a.0+v*(b.0-a.0),a.1+v*(b.1-a.1))); }
        if sb<=0.0 {out.push(b);}
        a=b;sa=sb;
    }
    assert!(out.len()>=3);
}
fn lloyd_pass(p: &mut Vec<f64>) -> (f64,f64) {
    let (f,h)=mesh(p);let n=p.len()/2;
    let mut head=vec![-1;n];let mut next=vec![-1;2*f.len()];let mut other=vec![0;2*f.len()];
    for (i,&a) in f.iter().enumerate() {
        if h[i]>=i as i32 {continue;}
        let (a,b,j)=(a as usize,f[after(i)] as usize,2*i);
        other[j]=b;next[j]=head[a];head[a]=j as i32;
        other[j+1]=a;next[j+1]=head[b];head[b]=(j+1) as i32;
    }
    let mut out=vec![0.0;p.len()];let (mut area,mut energy)=(0.0,0.0);
    let (mut a,mut b)=(Vec::with_capacity(32),Vec::with_capacity(32));
    for i in 0..n {
        let x=Pt::at(p,i);a.clear();
        a.extend([Pt(-x.0,-x.1),Pt(1.0-x.0,-x.1),Pt(1.0-x.0,1.0-x.1),Pt(-x.0,1.0-x.1)]);
        let mut j=head[i];
        while j>=0 { let k=j as usize;clip(&a,&mut b,Pt::at(p,other[k]).sub(x));std::mem::swap(&mut a,&mut b);j=next[k]; }
        let (mut z,mut mx,mut my,mut en)=(0.0,0.0,0.0,0.0);let mut u=a[a.len()-1];
        for &v in &a {let d=u.cross(v);z+=d;mx+=d*(u.0+v.0);my+=d*(u.1+v.1);en+=d*(quad(u.0,v.0)+quad(u.1,v.1));u=v;}
        area+=z/2.0;energy+=en/12.0;out[2*i]=x.0+mx/(3.0*z);out[2*i+1]=x.1+my/(3.0*z);
    }
    *p=out;(area,energy)
}
fn main() {
    const N:usize=50000;const V:usize=2000;
    let p=cloud(N,1207);let q=cloud(N,7769);let mut ids=vec![0;N];
    let start=Instant::now();let (f,h)=mesh(&p);let a=start.elapsed().as_nanos();
    let tri=f.chunks_exact(3).map(fingerprint).fold(0u32,u32::wrapping_add);
    let start=Instant::now();locate(&p,&f,&h,&q,&mut ids);let b=start.elapsed().as_nanos();
    let hash=ids.iter().fold(2166136261u32,|acc,&i| (acc^if i<0 {0} else {fingerprint(&f[i as usize..])}).wrapping_mul(16777619));
    let mut p=cloud(V,9347);let start=Instant::now();let (mut area,mut energy)=(0.0,f64::INFINITY);
    for _ in 0..=10 {let (a,e)=lloyd_pass(&mut p);assert!(e<energy);area=a;energy=e;}
    let c=start.elapsed().as_nanos();
    println!("{a} {b} {c} {}:{tri} {N}:{hash} {V}:{}:{}",f.len()/3,quant(area),quant(energy));
}
