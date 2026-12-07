//! Matched wheel sieve, Lehmer counting, and Brent factorization.
use std::{env, fs, time::Instant};
const W: [u32; 8] = [1, 7, 11, 13, 17, 19, 23, 29];
const MASK: [u8; 30] = [0,1,0,0,0,0,0,2,0,0,0,4,0,8,0,0,0,16,0,32,0,0,0,64,0,0,0,0,0,128];
const BOUND: usize = 500_000;
const PERIOD: usize = 30_030;
fn root(x: u64) -> usize {
    let r = (x as f64).sqrt() as u64;
    if r*r>x { (r-1) as usize } else if (r+1)*(r+1)<=x { (r+1) as usize } else { r as usize }
}
fn cube(x: u64) -> usize {
    let mut r = 1u64 << (64 - x.leading_zeros()).div_ceil(3);
    loop { let y = (2*r+x/(r*r))/3; if y>=r { return r as usize; } r=y; }
}
fn base_primes(n: usize) -> Vec<u32> {
    let mut odd = vec![0u8; n/2+1];
    for p in (3..=root(n as u64)).step_by(2) {
        if odd[p/2]==0 { for i in (p*p/2..odd.len()).step_by(p) { odd[i]=1; } }
    }
    let end = (n+1)/2;
    let k = 1+odd[1..end].iter().filter(|&&v|v==0).count();
    let mut out=Vec::with_capacity(k); out.push(2);
    for (i,&v) in odd[1..end].iter().enumerate() { if v==0 { out.push((2*i+3) as u32); } }
    out
}
fn sieve_pass(n: u32, ps: &[u32], mut out: Option<&mut [u32]>) -> usize {
    let mut pos=3;
    if let Some(ref mut a)=out { a[..3].copy_from_slice(&[2,3,5]); }
    let end=n/30+1;
    for base in (0..end).step_by(4096) {
        let size=(end-base).min(4096) as usize;
        let mut v=[0u8;4096];
        for &p in &ps[3..] {
            let first=p.max((base*30+p-1)/p);
            let z=first%30;
            for r in W {
                let x=p*(first+r+if r<z {30} else {0}-z);
                let b=MASK[(x%30) as usize];
                for j in ((x/30-base) as usize..size).step_by(p as usize) { v[j]|=b; }
            }
        }
        if base==0 {v[0]|=1;}
        if base+size as u32==end {
            for (k,r) in W.into_iter().enumerate() { if (end-1)*30+r>n {v[size-1]|=1<<k;} }
        }
        if let Some(ref mut a)=out {
            for (j,&b) in v[..size].iter().enumerate() {
                if b!=255 { for (k,r) in W.into_iter().enumerate() { if b&(1<<k)==0 {a[pos]=(base+j as u32)*30+r;pos+=1;} } }
            }
        } else { pos+=v[..size].iter().map(|b|8-b.count_ones() as usize).sum::<usize>(); }
    }
    pos
}
fn sieve(n:u32)->Vec<u32> {
    let ps=base_primes(root(u64::from(n)));
    let mut out=vec![0;sieve_pass(n,&ps,None)];
    assert_eq!(sieve_pass(n,&ps,Some(&mut out)),out.len());
    out
}
struct Tables { ps:Vec<u32>, pi:Vec<u32>, ph:Vec<u32> }
impl Tables {
    fn new()->Self {
        let ps=base_primes(BOUND);
        let mut pi=vec![0;BOUND+1];
        let mut k=0;
        for (i,v) in pi.iter_mut().enumerate().skip(2) { if ps.get(k)==Some(&(i as u32)){k+=1;}*v=k as u32; }
        let mut ph=vec![0;7*PERIOD];
        for (x,v) in ph[..PERIOD].iter_mut().enumerate(){*v=x as u32;}
        for a in 1..=6 {
            let p=ps[a-1] as usize; let b=(a-1)*PERIOD;
            for x in 0..PERIOD {ph[b+PERIOD+x]=ph[b+x]-ph[b+x/p];}
        }
        Self{ps,pi,ph}
    }
    fn phi(&self,x:u64,a:usize)->u64 {
        if x<=1 || a==0 {return x;}
        if a<=6 {
            let b=a*PERIOD;let d=x/PERIOD as u64;let r=(x%PERIOD as u64) as usize;
            return d*u64::from(self.ph[b+PERIOD-1])+u64::from(self.ph[b+r]);
        }
        let p=u64::from(self.ps[a-1]);
        if x<=p {return 1;}
        if x<=BOUND as u64 && x<p*p {return u64::from(self.pi[x as usize])+1-a as u64;}
        self.phi(x,a-1)-self.phi(x/p,a-1)
    }
    fn lehmer(&self,x:u64)->u64 {
        if x<=BOUND as u64 {return u64::from(self.pi[x as usize]);}
        let r=root(x);let a=self.pi[root(r as u64)] as usize;let b=self.pi[r] as usize;let c=self.pi[cube(x)] as usize;
        let mut sum=self.phi(x,a)+((b+a-2)*(b-a+1)/2) as u64;
        for i in a..b {
            let w=x/u64::from(self.ps[i]);sum-=self.lehmer(w);
            if i<c {for j in i..self.pi[root(w)] as usize {sum-=self.lehmer(w/u64::from(self.ps[j]))-j as u64;}}
        }
        sum
    }
}
fn mul(a:u64,b:u64,n:u64)->u64{ (u128::from(a)*u128::from(b)%u128::from(n)) as u64 }
fn gcd(mut a:u64,mut b:u64)->u64{while b!=0{(a,b)=(b,a%b);}a}
fn step(a:u64,c:u64,n:u64)->u64 {let x=mul(a,a,n)+c;if x>=n{x-n}else{x}}
fn rho(n:u64,s:u64)->u64 {
    let (mut y,c,mut span,mut fuel)=((s+1)%n,(2*s+1)%n,1,131072);
    while span<fuel {
        let x=y;
        for _ in 0..span{y=step(y,c,n);}
        fuel-=span;
        let mut left=span;
        while left>0 && fuel>0 {
            let k=left.min(fuel).min(64);let mut saved=y;let mut q=1;
            for _ in 0..k{y=step(y,c,n);q=mul(q,x.abs_diff(y),n);}
            fuel-=k;left-=k;
            let d=gcd(q,n);
            if d==n {
                for _ in 0..k.min(fuel){saved=step(saved,c,n);let g=gcd(x.abs_diff(saved),n);if g==n{return 0;}if g>1{return g;}}
                return 0;
            }
            if d>1{return d;}
        }
        span*=2;
    }
    0
}
fn factors(n:u64,row:&[u64])->u64 {
    if n>1 && row[1..].contains(&n){return n;}
    for s in 1..=16{let d=rho(n,s);if d>1 && d<n && n%d==0{return factors(d,row)+factors(n/d,row);}}
    panic!("unsplit composite {n}");
}
fn main(){
    let contents=fs::read_to_string(env::args().nth(1).unwrap()).unwrap();
    let rows:Vec<Vec<u64>>=contents.lines().map(|row|row.split_whitespace().map(|v|v.parse().unwrap()).collect()).collect();
    assert_eq!(rows.len(),200);assert!(rows.iter().all(|r|r.len()==4 && r[0]==r[1]*r[2]*r[3]));
    let t=Instant::now();let ps=sieve(10_000_000);let a=t.elapsed().as_nanos();
    let sum:u64=ps.iter().map(|&p|u64::from(p)).sum();
    let t=Instant::now();let pi=Tables::new().lehmer(1_000_000_000);let b=t.elapsed().as_nanos();
    let t=Instant::now();let f:u64=rows.iter().map(|r|factors(r[0],r)).sum();let c=t.elapsed().as_nanos();
    println!("{a} {b} {c} {}:{sum} {pi} {f}",ps.len());
}
