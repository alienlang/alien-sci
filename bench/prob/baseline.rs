//! Rust reference: dense scaled HMM, probability-space elimination, and HMC.
use std::{env, thread};
const K: usize = 32;
const T: usize = 50000;
const D: usize = 10;
fn quant(x: f64) -> i64 { (x * 100000.0) as i64 }
fn obs(i: usize) -> usize { (7*i+i/13)%8 }
fn table(n: usize, em: bool) -> Vec<f64> {
    let mut a=vec![0.0; K*n];
    for i in 0..K {
        let mut sum=0;
        for j in 0..n {
            let w=1+(i*17+j*13)%31+if em { if i%8==j {100} else {0} } else if i==j {200} else {0};
            a[i*n+j]=w as f64; sum+=w;
        }
        for j in 0..n { a[i*n+j]/=sum as f64; }
    }
    a
}
fn hmm() -> String {
    let (a,e)=(table(K,false),table(8,true));
    let la:Vec<_>=a.iter().map(|x|x.ln()).collect();
    let le:Vec<_>=e.iter().map(|x|x.ln()).collect();
    let (mut alpha,mut w,mut path)=(vec![0.0;K*T],vec![0u8;K*T],vec![0u8;T]);
    let (mut score,mut next,mut b,mut bn)=([0.0;K],[0.0;K],[1.0;K],[0.0;K]);
    let (mut ll,mut gamma)=(0.0,0.0);
    for t in 0..T {
        let (y,mut z)=(obs(t),0.0);
        for j in 0..K {
            let (mut sum,mut best,mut old)=(1.0/K as f64,(1.0/K as f64).ln(),0);
            if t>0 {
                (sum,best)=(0.0,f64::NEG_INFINITY);
                for i in 0..K {
                    sum+=alpha[(t-1)*K+i]*a[i*K+j];
                    let s=score[i]+la[i*K+j];
                    if s>best {(best,old)=(s,i);}
                }
            }
            alpha[t*K+j]=sum*e[j*8+y]; z+=alpha[t*K+j];
            next[j]=best+le[j*8+y]; w[t*K+j]=old as u8;
        }
        for j in 0..K {alpha[t*K+j]/=z;}
        std::mem::swap(&mut score,&mut next); ll+=z.ln();
    }
    let mut max=0;
    for j in 1..K {if score[j]>score[max] {max=j;}}
    let best=score[max];
    for t in (0..T).rev() {
        path[t]=max as u8; max=w[t*K+max] as usize;
        if t%127==0 {
            let z:f64=(0..K).map(|j|alpha[t*K+j]*b[j]).sum();
            gamma+=alpha[t*K+t%K]*b[t%K]/z;
        }
        if t>0 {
            let (y,mut z)=(obs(t),0.0);
            for i in 0..K {
                bn[i]=(0..K).map(|j|a[i*K+j]*e[j*8+y]*b[j]).sum();
                z+=bn[i];
            }
            for i in 0..K {b[i]=bn[i]/z;}
        }
    }
    let ph=path.into_iter().fold(0u64,|h,j|(131*h+j as u64)%1000000007);
    format!("{}:{}:{}:{}",quant(ll),quant(best),quant(gamma),ph)
}
struct Factor {m:u32,a:Vec<f64>}
fn spread(mut i:usize,mut m:u32)->u32 {
    let mut s=0;
    while m!=0 {if i&1!=0 {s|=m&m.wrapping_neg();} i>>=1;m&=m-1;} s
}
fn pack(s:u32,mut m:u32)->usize {
    let (mut i,mut j)=(0,1);
    while m!=0 {if s&(m&m.wrapping_neg())!=0 {i|=j;}j<<=1;m&=m-1;} i
}
fn family(i:usize,pos:usize,value:usize)->Factor {
    let (c,e)=(1u32<<i,1u32<<pos);
    let (p,q)=(if i>0 {c>>1} else {0},if i%4==3 {c>>3} else {0});
    let m=(c|p|q)&!e;
    let a=(0..1usize<<m.count_ones()).map(|j| {
        let s=spread(j,m)|if value>0 {e} else {0};
        let k=usize::from(s&p!=0)+2*usize::from(s&q!=0);
        let z=(4+(i*11+k*7)%25) as f64/32.0;
        if s&c!=0 {z} else {1.0-z}
    }).collect();
    Factor{m,a}
}
fn bn()->String {
    let (mut sum,mut mass)=(0.0,0.0);
    for qi in 0..200 {
        let (x,pos,val)=(qi%20,(7*qi+13)%20,(qi/3)%2);
        let mut fs:Vec<_>=(0..20).map(|j|family(j,pos,val)).collect();
        for i in 0..20 {
            if i==x||i==pos {continue;}
            let bit=1<<i;
            let (bucket,mut left):(Vec<_>,Vec<_>)=fs.into_iter().partition(|f|f.m&bit!=0);
            let m=bucket.iter().fold(0,|m,f|m|f.m)&!bit;
            let a=(0..1usize<<m.count_ones()).map(|j| {
                let s=spread(j,m);
                let x:f64=bucket.iter().map(|f|f.a[pack(s,f.m)]).product();
                let y:f64=bucket.iter().map(|f|f.a[pack(s|bit,f.m)]).product(); x+y
            }).collect();
            left.push(Factor{m,a});fs=left;
        }
        let a:f64=fs.iter().map(|f|f.a[0]).product();
        let b:f64=fs.iter().map(|f|f.a[usize::from(f.m!=0)]).product();
        sum+=b/(a+b);mass+=(a+b).ln();
    }
    format!("{}:{}",quant(sum),quant(mass))
}
const GAMMA:u64=0x9e3779b97f4a7c15;
fn mix(mut z:u64)->u64 {
    z=(z^(z>>30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z=(z^(z>>27)).wrapping_mul(0x94d049bb133111eb); z^(z>>31)
}
fn eval(q:&[f64;D],g:&mut[f64;D])->f64 {
    let mut lp=0.0;
    for j in 0..D {
        let l=if j>0 {q[j-1]} else {0.0};
        let r=if j<D-1 {q[j+1]} else {0.0};
        let d=if j==0||j==D-1 {1.0} else {1.2025};
        g[j]=(0.45*(l+r)-d*q[j])/0.7975; lp+=(0.5*q[j])*g[j];
    }
    lp
}
fn kinetic(p:&[f64;D])->f64 { p.iter().map(|&x|(0.5*x)*x).sum() }
fn chain(id:u64)->String {
    let mut s=mix(713u64.wrapping_add(GAMMA.wrapping_mul(id+1)));
    let mut unit=|| {s=s.wrapping_add(GAMMA); 1.0-((mix(s)>>11) as f64)/9007199254740992.0};
    let (mut x,mut q,mut g,mut gg,mut v,mut p)=([id as f64-1.0;D],[0.0;D],[0.0;D],[0.0;D],[0.0;D],[0.0;D]);
    let (mut lp,mut yes)=(eval(&x,&mut g),0);
    let mut draws=vec![0.0;D*5000];
    for i in 0..5200 {
        for j in 0..D {
            v[j]=(-2.0*unit().ln()).sqrt()*(6.283185307179586*unit()).cos();
            p[j]=v[j]+(0.5*0.29)*g[j];q[j]=x[j];
        }
        let mut next=0.0;
        for k in 0..5 {
            for j in 0..D {q[j]+=0.29*p[j];}
            next=eval(&q,&mut gg);
            let eps=if k==4 {0.5*0.29} else {0.29};
            for j in 0..D {p[j]+=eps*gg[j];}
        }
        let delta=(next-lp)+(kinetic(&v)-kinetic(&p));let u=unit();
        if delta>=0.0||u.ln()<delta {if i>=200 {yes+=1;}lp=next;x=q;g=gg;}
        if i>=200 {draws[(i-200)*D..(i-199)*D].copy_from_slice(&x);}
    }
    let sum:f64=draws.iter().enumerate().map(|(i,x)|(1+i%D) as f64*x).sum();
    format!(":{}:{}",yes,quant(sum))
}
fn hmc(par:bool)->String {
    let mut out=String::from("HMC");
    if par {
        let threads:Vec<_>=(0..4).map(|id|thread::spawn(move||chain(id))).collect();
        for t in threads { out.push_str(&t.join().unwrap()); }
    } else {
        for id in 0..4 {out.push_str(&chain(id));}
    }
    out
}
fn main(){
    let w=env::args().nth(1).expect("workload");
    let result=match w.as_str(){"hmm"=>hmm(),"bn"=>bn(),"hmc1"=>hmc(false),"hmc4"=>hmc(true),_=>panic!("unknown workload")};
    println!("CHECK {}",result);
}
