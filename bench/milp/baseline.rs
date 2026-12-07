// Contiguous, zero-dependency Rust implementation of the common MILP benchmark algorithm.
use std::{cmp::Ordering, collections::BinaryHeap, env, fs, rc::Rc, time::Instant};
const EPS: f64 = 1e-12;

#[derive(Clone, Copy)]
struct Face { col: usize, sign: f64, cap: f64 }
struct Model { h: usize, w: usize, k: usize, a: Vec<f64>, b: Vec<f64>, c: Vec<f64> }
struct Dict { h: usize, w: usize, d: Vec<f64>, basic: Vec<isize>, free: Vec<isize> }
impl Dict {
    fn new(h: usize, w: usize) -> Self {
        Self { h, w, d: vec![0.; (h + 2) * (w + 2)], basic: vec![0; h], free: vec![0; w + 1] }
    }
    fn at(&self, i: usize, j: usize) -> f64 { self.d[i * (self.w + 2) + j] }
    fn set(&mut self, i: usize, j: usize, v: f64) { self.d[i * (self.w + 2) + j] = v; }
    fn pivot(&mut self, r: usize, s: usize) {
        let w = self.w + 2;
        let p = r * w;
        let d = &mut self.d;
        let z = d[p + s];
        for i in 0..self.h + 2 {
            let off = i * w;
            if i == r || d[off+s] == 0. { continue; }
            let f = d[off+s] / z;
            for j in 0..w { if j != s { d[off+j] -= f * d[p+j]; } }
            d[off+s] = -f;
        }
        d[p+s] = 1.;
        for v in &mut d[p..p+w] { *v /= z; }
        std::mem::swap(&mut self.basic[r], &mut self.free[s]);
    }
    fn primal(&mut self, obj: usize, limit: usize) {
        let rhs = self.w + 1;
        for left in (0..=limit).rev() {
            let s = (0..rhs).filter(|&j| self.free[j] >= 0 && self.at(obj,j) < -EPS)
                            .min_by_key(|&j| self.free[j]);
            let Some(s) = s else { return; };
            assert!(left > 0, "primal budget");
            let dust = EPS * (0..self.h).map(|i| self.at(i,s).abs()).fold(1.0, f64::max);
            let rows = (0..self.h).filter(|&i| self.at(i,s) > dust);
            let theta = rows.clone().map(|i| (self.at(i,rhs)+EPS).max(0.) / self.at(i,s)).fold(f64::INFINITY, f64::min);
            let ratio = |i| self.at(i,rhs).max(0.) / self.at(i,s);
            let r = if left & 63 != 0 {
                rows.filter(|&i| ratio(i) <= theta).min_by(|&i,&j| self.at(j,s).partial_cmp(&self.at(i,s)).unwrap().then(self.basic[i].cmp(&self.basic[j])))
            } else {
                rows.min_by(|&i,&j| ratio(i).partial_cmp(&ratio(j)).unwrap().then(self.basic[i].cmp(&self.basic[j])))
            };
            self.pivot(r.expect("unexpected primal ray"),s);
        }
    }
    fn dual(&mut self) -> bool {
        let rhs = self.w + 1;
        for left in (0..=10000).rev() {
            let r = (0..self.h).filter(|&i| self.at(i,rhs) < -EPS).min_by_key(|&i| self.basic[i]);
            let Some(r) = r else { return true; };
            let ratio = |j| self.at(self.h,j).max(0.) / -self.at(r,j);
            let dust = EPS * (0..rhs).filter(|&j| self.free[j] >= 0).map(|j| self.at(r,j).abs()).fold(1.0, f64::max);
            let s = (0..rhs).filter(|&j| self.free[j] >= 0 && self.at(r,j) < -dust)
                            .min_by(|&i,&j| ratio(i).partial_cmp(&ratio(j)).unwrap().then(self.free[i].cmp(&self.free[j])));
            match s { Some(s) if left > 0 => self.pivot(r,s), _ => return false }
        }
        false
    }
    fn append(&self, f: Face) -> Option<Self> {
        let (h,w)=(self.h,self.w);
        if self.basic.contains(&-1) { return None; }
        let mut next=Self::new(h+1,w);
        let k=(w+2)*h;
        next.d[..k].copy_from_slice(&self.d[..k]);
        next.d[k+w+2..k+2*(w+2)].copy_from_slice(&self.d[k..k+w+2]);
        next.basic[..h].copy_from_slice(&self.basic);next.basic[h]=(w+h) as isize;
        next.free.copy_from_slice(&self.free);
        next.set(h,w+1,f.sign*f.cap);
        if let Some(j)=self.free.iter().position(|&id|id==f.col as isize) { next.set(h,j,f.sign); }
        if let Some(i)=self.basic.iter().position(|&id|id==f.col as isize) {
            for j in 0..w+2 { if j==w+1 || self.free[j]>=0 { next.set(h,j,next.at(h,j)-f.sign*self.at(i,j)); } }
        }
        next.dual().then_some(next)
    }
}
fn cold(m:&Model,faces:&[Face])->Option<Dict>{
 let (w,h)=(m.w,m.h+faces.len());let mut d=Dict::new(h,w);
 for i in 0..m.h {d.d[i*(w+2)..i*(w+2)+w].copy_from_slice(&m.a[i*w..(i+1)*w]);d.set(i,w+1,m.b[i]);}
 for (n,f) in faces.iter().enumerate(){d.set(m.h+n,f.col,f.sign);d.set(m.h+n,w+1,f.sign*f.cap);}
 d.d[h*(w+2)..h*(w+2)+w].copy_from_slice(&m.c);d.set(h+1,w,1.);
 let mut r=0;
 for i in 0..h {d.basic[i]=(w+i) as isize;d.set(i,w,-1.);if d.at(i,w+1)<d.at(r,w+1){r=i}}
 for j in 0..w {d.free[j]=j as isize;} d.free[w]=-1;
 if d.at(r,w+1) < 0. {
   d.pivot(r,w);d.primal(h+1,9999);if d.at(h+1,w+1) < -EPS {return None;}
   if let Some(i)=d.basic.iter().position(|&id|id==-1){
     let mut s=None;let mut best=EPS;
     for j in 0..=w {let v=d.at(i,j).abs();if d.free[j]>=0 && v>best{s=Some(j);best=v;}}
     if let Some(j)=s{d.set(i,w+1,0.);d.pivot(i,j);}
   }
 }
 d.primal(h,10000);Some(d)
}
struct Job { lb:f64, ticket:usize, basis:Option<Rc<Dict>>, faces:Vec<Face> }
impl Ord for Job { fn cmp(&self,o:&Self)->Ordering{o.lb.partial_cmp(&self.lb).unwrap().then(o.ticket.cmp(&self.ticket))} }
impl PartialOrd for Job { fn partial_cmp(&self,o:&Self)->Option<Ordering>{Some(self.cmp(o))} }
impl PartialEq for Job { fn eq(&self,o:&Self)->bool{self.ticket==o.ticket && self.lb==o.lb} }
impl Eq for Job {}
fn dot(a:&[f64],x:&[f64])->f64{a.iter().zip(x).map(|(&a,&b)|a*b).sum()}
fn closed(lb:f64,best:f64)->bool{best.is_finite() && best-lb<=1e-9*best.abs().max(1.)}
fn solve(m:&Model)->(i64,usize){
 let mut q=BinaryHeap::from([Job{lb:f64::NEG_INFINITY,ticket:0,basis:None,faces:vec![]}]);
 let (mut best,mut nodes,mut ticket)=(f64::INFINITY,0,1);
 while let Some(j)=q.pop(){
   if closed(j.lb,best){continue;}nodes+=1;assert!(nodes<=4096,"node budget");
   let t=j.basis.and_then(|b|b.append(*j.faces.last().unwrap())).or_else(||cold(m,&j.faces));
   let Some(t)=t else {continue;};
   let mut x=vec![0.;m.w];for (i,&k) in t.basic.iter().enumerate(){if k>=0 && (k as usize)<m.w{x[k as usize]=t.at(i,m.w+1).max(0.);}}
   let mut z=x.clone();let (mut col,mut frac)=(None,0.);
   for i in 0..m.k{z[i]=(x[i]+0.5).floor();let gap=(x[i]-x[i].floor()).min(x[i].ceil()-x[i]);if gap>frac{col=Some(i);frac=gap;}}
   if (0..m.h).all(|i|dot(&m.a[i*m.w..],&z)<=m.b[i]+1e-7){best=best.min(dot(&m.c,&z));}
   let lb=j.lb.max(dot(&m.c,&x)); if closed(lb,best){continue;}
   let col=col.expect("invalid integral candidate");let f=x[col].floor();
   let mut faces=[Face{col,sign:1.,cap:f},Face{col,sign:-1.,cap:f+1.}];
   if x[col]-f>0.5{faces.swap(0,1);}
   let t=Rc::new(t);
   for f in faces{let mut fs=j.faces.clone();fs.push(f);q.push(Job{lb,ticket,basis:Some(t.clone()),faces:fs});ticket+=1;}
 }
 assert!(best.is_finite() && (best-best.round()).abs()<=1e-9,"nonintegral or absent objective");(best.round() as i64,nodes)
}
fn load(path:&str)->Model {
 let s=fs::read_to_string(path).expect("fixture read");
 let mut xs=s.trim_matches(|c:char|c=='('||c==')'||c.is_whitespace()).split_whitespace();
 let mut next=||xs.next().expect("missing fixture lane").parse::<f64>().expect("invalid fixture lane");
 let (h,w,k)=(next() as usize,next() as usize,next() as usize);
 let c=(0..w).map(|_|next()).collect();let mut b:Vec<f64>=(0..h).map(|_|next()).collect();
 let mut a=vec![0.;(h+w)*w];for v in &mut a[..h*w]{*v=next();}
 for j in 0..w{a[(h+j)*w+j]=1.;b.push(1.);}
 Model{h:h+w,w,k,a,b,c}
}
fn main(){
 let args:Vec<_>=env::args().collect();let m=load(&args[1]);let reps=args[2].parse::<usize>().expect("repetitions");assert!(reps>0);
 let mut want=(0,0);for _ in 0..12{want=std::hint::black_box(solve(&m));}
 let start=Instant::now();let(mut v,mut n)=(0,0);
 for _ in 0..reps{(v,n)=std::hint::black_box(solve(&m));assert_eq!((v,n),want,"unstable solve");}
 println!("{:.6} {}:{}",start.elapsed().as_secs_f64()*1000./reps as f64,v,n);
}
