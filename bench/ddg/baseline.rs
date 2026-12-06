//! Independent Rust reference for the closed icosphere fixtures.
use std::{env, f64::consts::TAU, fs, time::Instant};

type V = [f64; 3];
struct Mesh { p: Vec<V>, t: Vec<usize> }
struct Lap { ptr: Vec<usize>, len: Vec<usize>, col: Vec<usize>, val: Vec<f64>, mass: Vec<f64>, angle: Vec<f64>, time: f64 }
struct Geometry { l: Lap, h: Vec<f64>, k1: Vec<f64>, k2: Vec<f64> }

fn add(a: V,b: V) -> V { [a[0]+b[0],a[1]+b[1],a[2]+b[2]] }
fn sub(a: V,b: V) -> V { [a[0]-b[0],a[1]-b[1],a[2]-b[2]] }
fn mul(a: V,b: f64) -> V { [a[0]*b,a[1]*b,a[2]*b] }
fn dot(a: V,b: V) -> f64 { (a[0]*b[0]+a[1]*b[1])+a[2]*b[2] }
fn cross(a: V,b: V) -> V { [a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]] }
fn norm(a: V) -> f64 { dot(a,a).sqrt() }

fn load(path: &str) -> Mesh {
    let data=fs::read(path).expect("matrix input");
    let word=|i| u32::from_le_bytes(data[i..i+4].try_into().unwrap()) as usize;
    let (n,f)=(word(0),word(4));
    let p=(0..n).map(|i| std::array::from_fn(|a| {
        let k=8+24*i+8*a; f64::from_le_bytes(data[k..k+8].try_into().unwrap())
    })).collect();
    let t=(0..3*f).map(|i| word(8+24*n+4*i)).collect();
    Mesh{p,t}
}

impl Lap {
    fn put(&mut self,i:usize,j:usize,v:f64) {
        let end=self.ptr[i]+self.len[i]; let mut k=self.ptr[i];
        while k<end && self.col[k]<j {k+=1;}
        if k<end && self.col[k]==j {self.val[k]+=v;return;}
        self.col.copy_within(k..end,k+1); self.val.copy_within(k..end,k+1);
        self.col[k]=j; self.val[k]=v; self.len[i]+=1;
    }
    fn row(&self,i:usize) -> std::ops::Range<usize> { self.ptr[i]..self.ptr[i]+self.len[i] }
    fn diag(&self,i:usize) -> f64 { self.row(i).find(|&j|self.col[j]==i).map_or(0.,|j|self.val[j]) }
    fn apply(&self,x:&[f64],y:&mut [f64],alpha:f64,beta:f64,pin:usize) {
        for (i,y) in y.iter_mut().enumerate() {
            if i==pin {*y=x[i];continue;}
            let mut s=0.;
            for k in self.row(i) {
                let j=self.col[k];if j==pin {continue;}
                let mut v=alpha*self.val[k];if j==i {v+=beta*self.mass[i];};s+=v*x[j];
            }
            *y=s;
        }
    }
}

fn assemble(p:&[V],t:&[usize]) -> Lap {
    let n=p.len();let mut ptr=vec![0;n+1];
    for &i in t {ptr[i+1]+=2;}
    for i in 0..n {ptr[i+1]+=ptr[i]+1;}
    let size=ptr[n];let mut l=Lap{ptr,len:vec![0;n],col:vec![0;size],val:vec![0.;size],mass:vec![0.;n],angle:vec![0.;n],time:0.};
    let mut length=0.;
    for idx in t.chunks_exact(3) {
        let (a,b,c)=(p[idx[0]],p[idx[1]],p[idx[2]]);
        let (ab,ac,bc)=(sub(b,a),sub(c,a),sub(c,b));
        let area=norm(cross(ab,ac));let d=[dot(ab,ac),-dot(ab,bc),dot(ac,bc)];
        let s=[dot(bc,bc),dot(ac,ac),dot(ab,ab)];let q=d.map(|x| x/area);
        length+=s[2].sqrt()+s[0].sqrt()+s[1].sqrt();
        for k in 0..3 {
            let (j,h,i)=((k+1)%3,(k+2)%3,idx[k]);
            l.mass[i]+=if d[k]<0. {area*0.25} else if d[j]<0.||d[h]<0. {area*0.125} else {(0.125*s[j])*q[j]+(0.125*s[h])*q[h]};
            l.angle[i]+=area.atan2(d[k]);
            l.put(i,i,0.5*(q[j]+q[h]));l.put(idx[j],idx[h],-0.5*q[k]);l.put(idx[h],idx[j],-0.5*q[k]);
        }
    }
    length/=t.len() as f64;l.time=length*length;l
}

fn geometry(m:&Mesh) -> Geometry {
    let l=assemble(&m.p,&m.t);let n=m.p.len();let (mut h,mut k1,mut k2)=(vec![0.;n],vec![0.;n],vec![0.;n]);
    for (i,&a) in m.p.iter().enumerate() {
        let mut v=[0.;3];
        for j in l.row(i) {v=add(v,mul(sub(m.p[l.col[j]],a),l.val[j]));}
        h[i]=norm(v)/(2.*l.mass[i]);let root=(h[i]*h[i]-(TAU-l.angle[i])/l.mass[i]).max(0.).sqrt();
        k1[i]=h[i]+root;k2[i]=h[i]-root;
    }
    Geometry{l,h,k1,k2}
}

fn inner(a:&[f64],b:&[f64]) -> f64 {a.iter().zip(b).map(|(a,b)|a*b).sum()}
fn solve(l:&Lap,x:&mut [f64],b:&[f64],alpha:f64,beta:f64,pin:usize) {
    let n=x.len();let (mut p,mut r,mut q,mut di)=(vec![0.;n],vec![0.;n],vec![0.;n],vec![0.;n]);
    l.apply(x,&mut q,alpha,beta,pin);let mut rz=0.;
    for i in 0..n {
        di[i]=if i==pin {1.} else {1./(alpha*l.diag(i)+beta*l.mass[i])};
        r[i]=b[i]-q[i];p[i]=di[i]*r[i];rz+=r[i]*p[i];
    }
    let tol=1e-26*inner(b,b);
    for _ in 0..10000 {
        if inner(&r,&r)<=tol {return;}
        l.apply(&p,&mut q,alpha,beta,pin);let a=rz/inner(&p,&q);let mut next=0.;
        for i in 0..n {x[i]+=a*p[i];r[i]-=a*q[i];next+=r[i]*(di[i]*r[i]);}
        let scale=next/rz;rz=next;
        for i in 0..n {p[i]=di[i]*r[i]+scale*p[i];}
    }
    panic!("PCG did not converge");
}

fn heat(m:&Mesh) -> Vec<f64> {
    let l=assemble(&m.p,&m.t);let n=m.p.len();let (mut b,mut u,mut d)=(vec![0.;n],vec![0.;n],vec![0.;n]);
    b[0]=1.;solve(&l,&mut u,&b,l.time,1.,usize::MAX);b[0]=0.;
    for tr in m.t.chunks_exact(3) {
        let (i,j,h)=(tr[0],tr[1],tr[2]);let (a,c)=(sub(m.p[j],m.p[i]),sub(m.p[h],m.p[i]));
        let n=cross(a,c);let n=mul(n,1./norm(n));let (g,q)=(cross(c,n),cross(n,a));
        let v=add(mul(g,u[j]-u[i]),mul(q,u[h]-u[i]));let mag=norm(v);if mag==0. {continue;}
        let field=mul(v,-1./mag);let (y,z)=(0.5*dot(g,field),0.5*dot(q,field));b[i]-=y+z;b[j]+=y;b[h]+=z;
    }
    b[0]=0.;solve(&l,&mut d,&b,1.,0.,0);d.iter_mut().for_each(|v|*v=v.max(0.));d
}

fn flow(m:&Mesh) -> Vec<V> {
    let mut p=m.p.clone();let (mut x,mut b)=(vec![0.;p.len()],vec![0.;p.len()]);
    for _ in 0..5 {
        let l=assemble(&p,&m.t);
        for a in 0..3 {
            for i in 0..p.len() {x[i]=p[i][a];b[i]=l.mass[i]*x[i];}
            solve(&l,&mut x,&b,0.0007,1.,usize::MAX);
            for i in 0..p.len() {p[i][a]=x[i];}
        }
    }
    p
}

fn quant(x:f64,k:f64) -> i64 {(x*k).round() as i64}
fn weight(i:usize) -> f64 {(1+i%17) as f64}
fn run(a:&Mesh,b:&Mesh,report:bool) {
    let t0=Instant::now();let g=geometry(a);let t1=Instant::now();let d=heat(b);let t2=Instant::now();let x=flow(b);let t3=Instant::now();
    if !report {return;}
    let (mut mass,mut trace,mut k,mut h,mut k1,mut k2,mut dist,mut xyz)=(0.,0.,0.,0.,0.,0.,0.,0.);
    for i in 0..a.p.len() {
        let w=weight(i);mass+=g.l.mass[i];trace+=g.l.diag(i);k+=TAU-g.l.angle[i];h+=w*g.h[i];k1+=w*g.k1[i];k2+=w*g.k2[i];
    }
    for (i,&v) in d.iter().enumerate() {dist+=weight(i)*v;for j in 0..3 {xyz+=weight(3*i+j)*x[i][j].abs();}}
    println!("{} {} {} {}:{}:{}:{}:{}:{} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),
        quant(mass,1e8),quant(trace,1e5),quant(k,1e8),quant(h,1e4),quant(k1,1e4),quant(k2,1e4),quant(dist,1e5),quant(xyz,1e5));
}
fn main() {
    let args:Vec<_>=env::args().collect(); let a=load(&args[1]); let b=load(&args[2]);
    run(&a,&b,false);run(&a,&b,true);
}
