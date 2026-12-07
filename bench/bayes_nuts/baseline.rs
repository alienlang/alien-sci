//! Standalone Rust arm using packed slices and scoped threads for four chains.
use std::env;
use std::thread;
use std::time::Instant;

const D: usize = 16;
const OBS: usize = 24;
const NP: usize = 2048;
const PARAMS: usize = D + D*(D+1)/2;
const BASE: u32 = 2166136261;
const GAMMA: u64 = 0x9e3779b97f4a7c15;

fn mix(mut s: u64) -> u64 {
    s = (s ^ (s >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    s = (s ^ (s >> 27)).wrapping_mul(0x94d049bb133111eb);
    s ^ (s >> 31)
}
struct Rng(u64);
impl Rng {
    fn unit(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(GAMMA);
        ((mix(self.0) >> 11) as f64) / 9007199254740992.0
    }
    fn normal(&mut self) -> f64 {
        let r = (-2.0*(1.0-self.unit()).ln()).sqrt();
        r*(6.283185307179586*(1.0-self.unit())).cos()
    }
}
fn quant(x: f64, h: u32) -> u32 {
    assert!(x.is_finite() && x.abs() <= 1e12, "nonfinite benchmark lane");
    (h ^ ((100000.0*x) as i64 as u32)).wrapping_mul(16777619)
}
fn hash(x: &[f64], h: u32) -> u32 { x.iter().fold(h, |a, &v| quant(v,a)) }
fn design(n: usize, logistic: bool) -> Vec<f64> {
    (0..if logistic { n*OBS } else { 0 }).map(|k| {
        let (j, i) = (k/n, k%n);
        0.125*((((j+1)*(i+1)+3*(j%7))%17) as f64-8.0)
    }).collect()
}
fn evaluate(x: &[f64], q: &[f64], g: &mut [f64]) -> f64 {
    let n = q.len();
    let mu = (0.6/(0.4+0.6*(n as f64)))*q.iter().copied().sum::<f64>();
    let mut lp = 0.0;
    for i in 0..n { g[i] = 2.5*(mu-q[i]); lp += (0.5*q[i])*g[i]; }
    for (j,row) in x.chunks_exact(n).enumerate() {
        let y = if j*5%11 < 6 { 1.0 } else { -1.0 };
        let z = y*q.iter().zip(row).map(|(v,w)| v*w).sum::<f64>();
        let u = (-z.abs()).exp();
        lp += z.min(0.0)-(1.0+u).ln();
        let a = y*((if z<0.0 { 1.0 } else { u })/(1.0+u));
        for i in 0..n { g[i] += a*row[i]; }
    }
    lp
}

type Vec8 = [f64;8];
#[derive(Clone, Copy, Default)]
struct Phase { q: Vec8, p: Vec8, g: Vec8, lp: f64 }
struct Orbit<'a> { f: &'a [f64], v: Vec8, lp: f64, k: f64 }
struct Tree {
    lo: Phase, hi: Phase, pick: Phase, rho: Vec8, peak: f64, mass: f64,
    alpha: f64, steps: i32, valid: bool,
}

fn dot(a: &Vec8,p: &Vec8,v: &Vec8) -> f64 { (0..8).map(|i| a[i]*(p[i]*v[i])).sum() }
fn forward(a: &Phase,b: &Phase,r: &Vec8,v: &Vec8) -> bool {
    let x = dot(r,&a.p,v); let y = dot(r,&b.p,v);
    x.is_finite() && y.is_finite() && x > 0.0 && y > 0.0
}
fn leaf(mut x: Phase, o: &Orbit, eps: f64) -> Tree {
    let h = 0.5*eps;
    for i in 0..8 { x.p[i] += h*x.g[i]; x.q[i] += eps*(o.v[i]*x.p[i]); }
    x.lp = evaluate(o.f,&x.q,&mut x.g);
    for i in 0..8 { x.p[i] += h*x.g[i]; }
    let w = (x.lp-o.lp)+(o.k-0.5*dot(&x.p,&x.p,&o.v));
    let valid = w.is_finite() && w >= -1000.0;
    let alpha = if !w.is_finite() { 0.0 } else if w >= 0.0 { 1.0 } else { w.exp() };
    Tree { lo:x,hi:x,pick:x,rho:x.p,peak:w,mass:1.0,alpha,steps:1,valid }
}
fn reject(mut a: Tree,b: Tree) -> Tree { a.alpha+=b.alpha; a.steps+=b.steps; a.valid=false; a }
fn merge(a: &Tree,b: &Tree,v: &Vec8,r: &mut Rng,back: bool,outer: bool) -> Tree {
    let (l,h) = if back { (b,a) } else { (a,b) };
    let peak = a.peak.max(b.peak);
    let (u,w) = (a.mass*(a.peak-peak).exp(), b.mass*(b.peak-peak).exp());
    let mass = u+w;
    let den = if outer { u } else { mass };
    let t = 1.0-r.unit();
    let pick = if w>=den || t*den<w { b.pick } else { a.pick };
    let rho = std::array::from_fn(|i| l.rho[i]+h.rho[i]);
    let ra = std::array::from_fn(|i| l.rho[i]+h.lo.p[i]);
    let rb = std::array::from_fn(|i| l.hi.p[i]+h.rho[i]);
    let valid = forward(&l.lo,&h.hi,&rho,v) && forward(&l.lo,&h.lo,&ra,v) && forward(&l.hi,&h.hi,&rb,v);
    Tree { lo:l.lo,hi:h.hi,pick,rho,peak,mass,alpha:a.alpha+b.alpha,steps:a.steps+b.steps,valid }
}
fn edge(x: &Tree,back: bool) -> Phase { if back { x.lo } else { x.hi } }
fn build(x: Phase,o: &Orbit,eps: f64,depth: usize,r: &mut Rng,back: bool) -> Tree {
    if depth == 0 { return leaf(x,o,eps); }
    let a = build(x,o,eps,depth-1,r,back);
    if !a.valid { return a; }
    let b = build(edge(&a,back),o,eps,depth-1,r,back);
    if b.valid { merge(&a,&b,&o.v,r,back,false) } else { reject(a,b) }
}
fn transition(mut x: Phase,o: &mut Orbit,eps: f64,r: &mut Rng) -> Tree {
    for i in 0..8 { x.p[i] = r.normal()/o.v[i].sqrt(); }
    o.lp = x.lp; o.k = 0.5*dot(&x.p,&x.p,&o.v);
    let mut a = Tree { lo:x,hi:x,pick:x,rho:x.p,peak:0.0,mass:1.0,alpha:0.0,steps:0,valid:true };
    for j in 0..8 {
        if !a.valid { break; }
        let back = 1.0-r.unit()<0.5;
        let b = build(edge(&a,back),o,if back { -eps } else { eps },j,r,back);
        a = if b.valid { merge(&a,&b,&o.v,r,back,true) } else { reject(a,b) };
    }
    a
}
fn chain(f: &[f64],id: usize) -> (Vec<f64>,Vec8,f64) {
    let mut r = Rng(mix(1234u64.wrapping_add(GAMMA.wrapping_mul(id as u64+1))));
    let mut x = Phase { q:[[-0.6,-0.2,0.2,0.6][id];8], ..Phase::default() };
    x.lp=evaluate(f,&x.q,&mut x.g);
    let mut o = Orbit { f,v:[1.0;8],lp:0.0,k:0.0 };
    let mut draws = vec![0.0;8000];
    let (mut mean,mut m2) = ([0.0;8],[0.0;8]);
    let mut eps: f64 = 0.08;
    let mut avg = eps.ln();
    let (mut center,mut err) = (avg+2.302585092994046,0.0);
    let (mut lo,mut hi,mut count,mut da) = (75,100,0,0);
    for j in 0..1500 {
        let tr = transition(x,&mut o,eps,&mut r);
        x=tr.pick;
        if j>=500 { draws[(j-500)*8..(j-499)*8].copy_from_slice(&x.q); continue; }
        da+=1;
        let i = f64::from(da);
        let eta = 1.0/(i+10.0);
        err = (1.0-eta)*err+eta*(0.8-tr.alpha/f64::from(tr.steps));
        let z = (center-(i.sqrt()/0.05)*err).clamp(-20.0,8.0);
        let w = 1.0/(i*i.sqrt()).sqrt();
        avg = w*z+(1.0-w)*avg;
        eps = if j+1==500 { avg.exp() } else { z.exp() };
        if j>=lo && j<hi {
            count+=1;
            let c = f64::from(count);
            for i in 0..8 { let d = x.q[i]-mean[i]; mean[i]+=d/c; m2[i]+=d*(x.q[i]-mean[i]); }
            if j+1==hi {
                for i in 0..8 {
                    let t = (c/(c+5.0))*(m2[i]/(c-1.0))+0.005/(c+5.0);
                    if t.is_finite() && t>0.0 { o.v[i]=t.clamp(1e-8,1e8); }
                }
                mean.fill(0.0); m2.fill(0.0);
                eps=avg.exp(); avg=eps.ln().clamp(-20.0,8.0); center=avg+2.302585092994046; err=0.0; count=0; da=0;
                let span=2*(hi-lo); lo=hi; hi=if lo+3*span>=450 { 450 } else { lo+span };
            }
        }
    }
    (draws,o.v,eps)
}
fn nuts(logistic: bool,parallel: bool) -> (u32,u32) {
    let f = design(8,logistic);
    let rows: Vec<_> = if parallel {
        thread::scope(|s| {
            let f = &f;
            let jobs: Vec<_> = (0..4).map(|i| s.spawn(move || chain(f,i))).collect();
            jobs.into_iter().map(|j| j.join().expect("chain panicked")).collect()
        })
    } else { (0..4).map(|i| chain(&f,i)).collect() };
    let (mut summary,mut full) = (BASE,BASE);
    for (q,v,e) in &rows { full=quant(*e,hash(v,hash(q,full))); }
    for d in 0..8 {
        let (mut m,mut ss) = (0.0,0.0);
        for (q,_,_) in &rows { for &x in q[d..].iter().step_by(8) { m+=x; ss+=x*x; } }
        m/=4000.0;
        let sd = (ss/4000.0-m*m).sqrt();
        summary=quant((4.0*sd+0.5).floor(),quant((4.0*m+0.5).floor(),summary));
    }
    (summary,full)
}

fn rb(i: usize) -> usize { D+i*(i+1)/2 }
fn advi() -> u32 {
    let mut r=Rng(671);
    let f=design(D,true);
    let (mut x,mut m1,mut m2)=([0.0;PARAMS],[0.0;PARAMS],[0.0;PARAMS]);
    let (mut hist,mut diag,mut cov)=([0.0;600],[0.0;D],[0.0;D*D]);
    for i in 0..D { x[rb(i)+i]=0.8f64.ln(); }
    let (mut b1,mut b2)=(1.0,1.0);
    for value in &mut hist {
        let (mut grad,mut eps,mut elbo)=([0.0;PARAMS],[0.0;D],0.0);
        for i in 0..D { diag[i]=x[rb(i)+i].exp(); }
        for sample in 0..8 {
            let sign=if sample%2==0 { for e in &mut eps { *e=r.normal(); } 1.0 } else { -1.0 };
            let mut q=[0.0;D]; let mut g=[0.0;D];
            for i in 0..D {
                let mut z=diag[i]*eps[i];
                for j in 0..i { z+=x[rb(i)+j]*eps[j]; }
                q[i]=x[i]+sign*z;
            }
            elbo+=0.125*evaluate(&f,&q,&mut g);
            for i in 0..D {
                let a=0.125*g[i]; let z=sign*a;
                grad[i]+=a; grad[rb(i)+i]+=(z*eps[i])*diag[i];
                for j in 0..i { grad[rb(i)+j]+=z*eps[j]; }
            }
        }
        elbo+=1.4189385332046727*(D as f64);
        for i in 0..D { let j=rb(i)+i; grad[j]+=1.0; elbo+=x[j]; }
        *value=elbo;
        b1*=0.9; b2*=0.999;
        let mut row=0;
        for i in 0..PARAMS {
            let g=grad[i];
            m1[i]=0.9*m1[i]+0.1*g;
            m2[i]=0.999*m2[i]+((1.0-0.999)*g)*g;
            x[i]+=0.01*((m1[i]/(1.0-b1))/((m2[i]/(1.0-b2)).sqrt()+1e-8));
            if row<D && i==rb(row)+row { x[i]=x[i].clamp(-30.0,30.0); row+=1; }
        }
    }
    for i in 0..D { diag[i]=x[rb(i)+i].exp(); }
    for i in 0..D { for j in 0..D {
        let mut s=0.0;
        for k in 0..=i.min(j) {
            let a=if k==i { diag[i] } else { x[rb(i)+k] };
            let b=if k==j { diag[j] } else { x[rb(j)+k] };
            s+=a*b;
        }
        cov[i*D+j]=s;
    } }
    for i in 0..D { diag[i]=cov[i*D+i].sqrt(); }
    hash(&hist,hash(&cov,hash(&diag,hash(&x[..D],BASE))))
}
#[derive(Clone, Copy, Default)]
struct Particle { q: [f64;4], prior: f64, ll: f64 }
fn quad(x: f64) -> f64 { (-0.5*x)*x }
fn densities(p: &mut Particle) {
    let x=p.q[0]; let y=quad(x*0.25); let (a,b)=(quad(x+4.0),quad(x-4.0));
    p.prior=((y+quad(p.q[1]))+quad(p.q[2]))+quad(p.q[3]);
    p.ll=(a.max(b)-0.5568528194400547)+(1.0+(a.min(b)-a.max(b)).exp()).ln()-y;
}
struct Weights { beta: f64, sum: f64, ess: f64 }
fn moments(x: &[Particle], beta: f64, prev: f64, peak: f64) -> Weights {
    let (mut s,mut ss)=(0.0,0.0);
    for p in x { let w=((beta-prev)*(p.ll-peak)).exp(); s+=w; ss+=w*w; }
    Weights { beta,sum:s,ess:s*s/ss }
}
fn smc() -> u32 {
    let mut x=vec![Particle::default();NP]; let mut y=x.clone();
    let mut rng=Rng(229);
    for p in &mut x {
        for j in 0..4 { p.q[j]=if j==0 { 4.0 } else { 1.0 }*rng.normal(); }
        densities(p);
    }
    rng=Rng(224);
    let mut path=vec![0.0]; let mut hist=Vec::new(); let (mut beta,mut z)=(0.0,0.0);
    for _ in 0..16 {
        if beta==1.0 { break; }
        let peak=x.iter().fold(f64::NEG_INFINITY,|a,p| a.max(p.ll));
        let mut w=moments(&x,1.0,beta,peak);
        if w.ess<0.8*(NP as f64) {
            w=Weights { beta,sum:NP as f64,ess:NP as f64 };
            let mut hi=1.0;
            for _ in 0..40 {
                let mid=0.5*(w.beta+hi);
                if mid==w.beta || mid==hi { break; }
                let q=moments(&x,mid,beta,peak);
                if q.ess>=0.8*(NP as f64) { w=q; } else { hi=mid; }
            }
        }
        let delta=w.beta-beta; let spacing=w.sum/(NP as f64);
        assert!(delta>0.0,"no positive temperature increment");
        z+=delta*peak+spacing.ln(); beta=w.beta; path.push(beta); hist.push(w.ess);
        let u=rng.unit(); let mut cdf=(delta*(x[0].ll-peak)).exp(); let mut k=0;
        for (j,p) in y.iter_mut().enumerate() {
            while k+1<NP && cdf<w.sum && ((j as f64)+u)*spacing>=cdf { k+=1; cdf+=(delta*(x[k].ll-peak)).exp(); }
            *p=x[k];
        }
        for p in &mut y { for _ in 0..3 {
            let mut q=*p;
            for v in &mut q.q { *v+=1.35*rng.normal(); }
            densities(&mut q);
            if (q.prior-p.prior)+beta*(q.ll-p.ll)>(1.0-rng.unit()).ln() { *p=q; }
        } }
        std::mem::swap(&mut x,&mut y);
    }
    assert_eq!(beta,1.0,"temperature did not reach 1");
    let h=x.iter().fold(BASE,|a,p|hash(&p.q,a));
    hash(&hist,hash(&path,quant(z,h)))
}
fn main() {
    let w=env::args().nth(1).expect("missing workload");
    let t=Instant::now();
    let (c,f)=match w.as_str() {
        "gauss1" => nuts(false,false),
        "gauss4" => nuts(false,true),
        "logit1" => nuts(true,false),
        "logit4" => nuts(true,true),
        "advi" => { let h=advi(); (h,h) },
        "smc" => { let h=smc(); (h,h) },
        _ => panic!("unknown workload"),
    };
    println!("CHECK {c} {f} NS {}",t.elapsed().as_nanos());
}
