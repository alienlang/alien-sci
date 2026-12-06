//! Numeric comparison for the three fixed workloads. Reuse the older radial sweep.
#[allow(dead_code)]
mod geo {
    include!("../geo/geo_bench.rs");
    pub fn triangulate(p: &[f64]) -> Vec<i32> { delaunay(p) }
}
use geo::triangulate;
use std::time::Instant;

#[derive(Clone, Copy)]
struct Pt(f64, f64);
impl Pt {
    fn at(p: &[f64], i: i32) -> Self { Self(p[2*i as usize], p[2*i as usize+1]) }
    fn sub(self, b: Self) -> Self { Self(self.0-b.0, self.1-b.1) }
    fn dot(self, b: Self) -> f64 { self.0*b.0+self.1*b.1 }
    fn cross(self, b: Self) -> f64 { self.0*b.1-self.1*b.0 }
}
fn quad(a: f64, b: f64) -> f64 { (a*a+a*b)+b*b }
fn quant(a: f64, k: f64) -> i64 { (a*k+0.5).floor() as i64 }
fn cloud(n: usize, mut s: u32) -> Vec<f64> {
    (0..2*n).map(|_| {s=s.wrapping_mul(1664525).wrapping_add(1013904223); f64::from(s)/4294967296.0}).collect()
}
fn clip(p: &[Pt], out: &mut Vec<Pt>, m: Pt) {
    out.clear(); let k=m.dot(m)/2.0;
    let mut a=*p.last().expect("empty cell"); let mut sa=a.dot(m)-k;
    for &b in p {
        let sb=b.dot(m)-k;
        if (sa>0.0)!=(sb>0.0) {
            let v=sa/(sa-sb); out.push(Pt(a.0+v*(b.0-a.0),a.1+v*(b.1-a.1)));
        }
        if sb<=0.0 { out.push(b); }
        a=b; sa=sb;
    }
    assert!(out.len()>=3);
}
fn lloyd_pass(p: &mut Vec<f64>) -> (f64,f64) {
    let f=triangulate(p); let mut lists=vec![Vec::new();p.len()/2];
    for (j,&a) in f.iter().enumerate() {
        let b=f[if j%3==2 {j-2} else {j+1}]; lists[a as usize].push(b);lists[b as usize].push(a);
    }
    let mut out=vec![0.0;p.len()]; let mut area=0.0; let mut energy=0.0;
    let mut a=Vec::with_capacity(16); let mut b=Vec::with_capacity(16);
    for (i, ns) in lists.iter().enumerate() {
        let x=Pt::at(p,i as i32); a.clear();
        a.extend([Pt(-x.0,-x.1),Pt(1.0-x.0,-x.1),Pt(1.0-x.0,1.0-x.1),Pt(-x.0,1.0-x.1)]);
        for &j in ns { clip(&a,&mut b,Pt::at(p,j).sub(x));std::mem::swap(&mut a,&mut b); }
        let (mut z,mut mx,mut my,mut en)=(0.0,0.0,0.0,0.0); let mut u=a[a.len()-1];
        for &v in &a {
            let d=u.cross(v);z+=d;mx+=d*(u.0+v.0);my+=d*(u.1+v.1);en+=d*(quad(u.0,v.0)+quad(u.1,v.1));u=v;
        }
        area+=z/2.0;energy+=en/12.0;out[2*i]=x.0+mx/(3.0*z);out[2*i+1]=x.1+my/(3.0*z);
    }
    *p=out;(area,energy)
}
fn in_void(x: f64,y: f64) -> bool {
    y>6.0 && x>6.0 && x<8.0 || y>2.0 && y<4.0 && (x>2.0 && x<4.0 || x>8.0 && x<10.0)
}
fn boundary(a: Pt,b: Pt) -> usize {
    if (a.0-b.0).abs()+(a.1-b.1).abs()!=0.25 {return 0;}
    let (x,y)=((a.0+b.0)/2.0,(a.1+b.1)/2.0);
    let yes=if a.0==b.0 { x==0.0 || x==12.0 || (x==6.0 || x==8.0) && y>6.0 ||
        [2.0,4.0,8.0,10.0].contains(&x) && y>2.0 && y<4.0 }
    else { y==0.0 || y==8.0 && (x<6.0 || x>8.0) || y==6.0 && x>6.0 && x<8.0 ||
        (y==2.0 || y==4.0) && (x>2.0 && x<4.0 || x>8.0 && x<10.0) };
    usize::from(yes)
}
fn plate_seed() -> Vec<f64> {
    let mut p=Vec::with_capacity(3234);
    for y in 0..=32 { for x in 0..=48 {
        let (a,b)=(f64::from(x)*0.25,f64::from(y)*0.25);
        if !(in_void(a,b) || [4,20,44].contains(&x) && y%8==4) {p.extend([a,b]);}
    } }
    p
}
// The input already conforms to the grid PSLG. Check its barriers and insert computed centers.
fn refine_plate(mut p: Vec<f64>) -> (usize,f64,usize) {
    for _ in 0..4 {
        let f=triangulate(&p);let old=p.len();let (mut count,mut area,mut locks)=(0,0.0,0);
        for q in f.chunks_exact(3) {
            let (a,b,c)=(Pt::at(&p,q[0]),Pt::at(&p,q[1]),Pt::at(&p,q[2]));
            if in_void((a.0+b.0+c.0)/3.0,(a.1+b.1+c.1)/3.0) {continue;}
            let (u,v)=(b.sub(a),c.sub(a));let d=u.cross(v);assert!(d>0.0);
            count+=1;area+=d/2.0;locks+=boundary(a,b)+boundary(b,c)+boundary(c,a);
            let (bl,cl)=(u.dot(u),v.dot(v));
            if d/2.0>0.04 {
                let (x,y)=(a.0+(v.1*bl-u.1*cl)/(2.0*d),a.1+(u.0*cl-v.0*bl)/(2.0*d));
                if !p.chunks_exact(2).any(|q| q[0]==x && q[1]==y) {
                    assert!(!in_void(x,y));p.extend([x,y]);
                }
            } else {
                let w=c.sub(b);assert!(d>=0.3420201433256687*bl.max(cl).max(w.dot(w)));
            }
        }
        assert_eq!(locks,240);if old==p.len() {return (count,area,locks);}
    }
    panic!("refinement did not terminate");
}
fn main() {
    let p=cloud(20000,1207);let start=Instant::now();let f=triangulate(&p);let a=start.elapsed().as_nanos();
    let area=f.chunks_exact(3).map(|q| {let u=Pt::at(&p,q[0]);Pt::at(&p,q[1]).sub(u).cross(Pt::at(&p,q[2]).sub(u))*0.5}).sum();
    let mut p=cloud(2000,9347);let start=Instant::now();let mut metrics=(0.0,0.0);
    for _ in 0..6 {metrics=lloyd_pass(&mut p);} let b=start.elapsed().as_nanos();
    let plate=plate_seed();let start=Instant::now();let (n,pa,locks)=refine_plate(plate);let c=start.elapsed().as_nanos();
    println!("{a} {b} {c} {}:{} 2000:{}:{} {n}:{}:{locks}",f.len()/3,quant(area,1e9),quant(metrics.0,1e12),quant(metrics.1,1e12),quant(pa,1e9));
}
