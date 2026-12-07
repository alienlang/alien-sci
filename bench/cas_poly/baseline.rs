//! Exact Rust baseline with the same algorithm and fixtures as the other five arms.
mod bigint;
use bigint::{Q, Z};
use std::cmp::Ordering;
use std::time::Instant;

const MOD: i64 = 2147483647;
fn mix(h:i64,n:i64)->i64 { (h*1009+n).rem_euclid(MOD) }
fn dq(h:i64,q:&Q)->i64 { mix(mix(h,q.n.mod_word(MOD)),q.d.mod_word(MOD)) }
type P=Vec<Z>;
fn primitive(mut p:P)->P {
    let mut g=Z::new(0);
    for x in &p {g=g.gcd(x);if g.one(){return p;}}
    if !g.zero() {for x in &mut p {*x=x.div(&g);}}
    p
}
fn prem(a:&[Z],b:&[Z],signed:bool)->P {
    let mut r=a.to_vec(); let mut left=a.len()-b.len()+1;
    while r.len()>=b.len() {
        let (mut u,mut v)=(b[0].clone(),r[0].clone());
        if signed {
            let d=u.gcd(&v);
            if u.sign()<0 {v=v.neg();}
            v=v.div(&d);u=u.abs().div(&d);
        }
        let mut t=Vec::with_capacity(r.len()-1);
        for i in 1..r.len() {
            let mut x=u.mul(&r[i]);if i<b.len(){x=x.sub(&v.mul(&b[i]));}
            if !t.is_empty()||!x.zero(){t.push(x);}
        }
        r=if signed{primitive(t)}else{t};left-=1;
    }
    if !signed && !r.is_empty() && left!=0 {
        let g=b[0].pow(left);for x in &mut r{*x=x.mul(&g);}
    }
    r
}
fn gcd(a:&[Z],b:&[Z])->P {
    let (mut a,mut b)=(primitive(a.to_vec()),primitive(b.to_vec()));
    if a.len()<b.len(){std::mem::swap(&mut a,&mut b);}
    if b.is_empty(){return a;}
    if b.len()==1 {return vec![Z::new(1)];}
    let mut d=a.len()-b.len();let mut r=prem(&a,&b,false);
    if d%2==0{for x in &mut r {*x=x.neg();}}
    let mut lc=b[0].clone();let mut psi=lc.pow(d).neg();a=b;b=r;
    while !b.is_empty() {
        if b.len()==1{return vec![Z::new(1)];}
        d=a.len()-b.len();r=prem(&a,&b,false);
        if r.is_empty(){return primitive(b);}
        let beta=lc.neg().mul(&psi.pow(d));lc=b[0].clone();psi=lc.neg().pow(d).div(&psi.pow(d-1));
        a=b;b=r.into_iter().map(|x|x.div(&beta)).collect();
    }
    primitive(a)
}
fn sylvester(a:&[Z],b:&[Z])->Z {
    let (m,n)=(a.len()-1,b.len()-1);let k=m+n;
    if k==0{return Z::new(1);}
    let mut mat=vec![vec![Z::new(0);k];k];
    for (i,row) in mat.iter_mut().enumerate() {
        let (p,s)=if i<n{(a,i)}else{(b,i-n)};row[s..s+p.len()].clone_from_slice(p);
    }
    let mut prev=Z::new(1);let mut negative=false;
    for i in 0..k-1 {
        if mat[i][i].zero(){
            let Some(j)=((i+1)..k).find(|&j|!mat[j][i].zero())else{return Z::new(0);};
            mat.swap(i,j);negative=!negative;
        }
        let pivot=&mat[i][i].clone();
        for j in i+1..k {for t in i+1..k {
            mat[j][t]=pivot.mul(&mat[j][t]).sub(&mat[j][i].mul(&mat[i][t])).div(&prev);
        }}
        prev=pivot.clone();
    }
    let r=&mat[k-1][k-1];if negative{r.neg()}else{r.clone()}
}
fn deriv(a:&[Z])->P {
    a[..a.len()-1].iter().enumerate().map(|(i,x)|x.mul(&Z::new((a.len()-i-1) as i64))).collect()
}
fn quotient(a:&[Z],b:&[Z])->P {
    let mut a:Vec<Q>=a.iter().cloned().map(Q::from).collect();
    let b:Vec<Q>=b.iter().cloned().map(Q::from).collect();
    let mut out=Vec::new();let mut den=Z::new(1);
    for i in 0..=a.len()-b.len(){
        let q=a[i].div(&b[0]);den=den.lcm(&q.d);
        for j in 1..b.len(){a[i+j]=a[i+j].sub(&q.mul(&b[j]));}
        out.push(q);
    }
    primitive(out.into_iter().map(|q|q.n.mul(&den.div(&q.d))).collect())
}
fn chain(a:&[Z])->Vec<P> {
    let g=gcd(a,&deriv(a));let a=quotient(a,&g);let b=primitive(deriv(&a));let mut seq=vec![a,b];
    loop {
        let n=seq.len();let r=prem(&seq[n-2],&seq[n-1],true);
        if r.is_empty(){return seq;}
        seq.push(r.into_iter().map(|x|x.neg()).collect());
    }
}
#[derive(Copy,Clone)]
struct Sample { n:i32,root:bool }
fn sample(seq:&[P],x:&Q)->Sample {
    let (mut prev,mut out)=(0,Sample{n:0,root:false});
    for (i,p) in seq.iter().enumerate(){
        let(mut a,mut d)=(p[0].clone(),x.d.clone());
        for (j,c) in p.iter().enumerate().skip(1){
            a=a.mul(&x.n).add(&c.mul(&d));if j+1<p.len(){d=d.mul(&x.d);}
        }
        if i==0 {out.root=a.zero();}
        if !a.zero(){if prev!=0&&prev!=a.sign(){out.n+=1;}prev=a.sign();}
    }
    out
}
fn count(a:Sample,b:Sample)->i32 {a.n-b.n-i32::from(b.root)}
fn mid(a:&Q,b:&Q)->Q {a.add(b).div(&Q::int(2))}
type Interval=(Q,Q);
struct Cell {lo:Q,hi:Q,a:Sample,b:Sample,left:bool,right:bool}
fn infinity(seq:&[P], negative:bool)->Sample {
    let (mut prev,mut out)=(0,Sample{n:0,root:false});
    for p in seq {
        let mut s=p[0].sign();
        if negative && (p.len()-1)%2==1 {s=-s;}
        if prev!=0 && prev!=s {out.n+=1;}
        prev=s;
    }
    out
}
fn isolate(f:&[Z])->Vec<Interval> {
    let seq=chain(f);let a=&seq[0];let midlead=a[0].abs();let mut bound=Z::new(0);
    for x in &a[1..] {let y=x.abs().div(&midlead);if y.cmp(&bound)==Ordering::Greater{bound=y;}}
    bound=bound.add(&Z::new(2));
    let (lo,hi)=(Q::from(bound.neg()),Q::from(bound));
    let mut todo=vec![Cell{a:infinity(&seq,true),b:infinity(&seq,false),lo,hi,left:true,right:true}];let mut out=Vec::new();
    while let Some(x)=todo.pop(){
        let n=count(x.a,x.b);
        if x.left&&x.right&&(n==1||n==-1){out.push((x.lo,x.hi));}
        else if n>0{
            let m=mid(&x.lo,&x.hi);let s=sample(&seq,&m);let one=n==1;
            if count(s,x.b)>0{todo.push(Cell{lo:m.clone(),hi:x.hi,a:s,b:x.b,left:one,right:x.right});}
            if s.root{todo.push(Cell{lo:m.clone(),hi:m.clone(),a:s,b:s,left:true,right:true});}
            if count(x.a,s)>0{todo.push(Cell{lo:x.lo,hi:m,a:x.a,b:s,left:x.left,right:one});}
        }
    }
    out
}
fn refine(f:&[Z],mut x:Interval)->Interval {
    let seq=chain(f);let (mut a,b)=(sample(&seq,&x.0),sample(&seq,&x.1));
    assert_eq!(a.n-b.n+i32::from(a.root),1);
    if a.root{return (x.0.clone(),x.0);}
    if b.root{return (x.1.clone(),x.1);}
    let limit=Q::new(Z::new(1),Z::new(2).pow(64));
    while x.1.sub(&x.0).cmp(&limit)==Ordering::Greater {
        let m=mid(&x.0,&x.1);let s=sample(&seq,&m);
        if s.root{return (m.clone(),m);}
        if count(a,s)==1{x.1=m;}else{x.0=m;a=s;}
    }
    x
}
fn sturm()->i64 {
    let mut f=vec![Z::new(1)];
    for n in (1..=20).rev(){
        let mut p=f.clone();p.push(Z::new(0));
        for i in 1..p.len(){p[i]=p[i].sub(&Z::new(n).mul(&f[i-1]));}f=p;
    }
    let u=[1,0,0,0,0,0,0,0,-10000,200,-1].map(Z::new);let mut h=17;
    for p in [&f[..],&u[..]]{
        let ivs=isolate(p);h=mix(h,ivs.len() as i64);
        for x in ivs{let (a,b)=refine(p,x);h=dq(dq(h,&a),&b);}
    }
    h
}
fn coeffs(mut s:i64)->P {
    (0..21).map(|i|{s=(s*48271+19)%MOD;let x=s%19-9;Z::new(if i==0&&x==0{1}else{x})}).collect()
}
fn gcd_resultant()->i64 {
    let mut h=17;
    for i in 0..100 {
        let(a,b)=(coeffs(i+1),coeffs(i+200));let c=gcd(&a,&b);h=mix(h,c.len() as i64);
        for x in c.iter().rev(){h=dq(h,&Q::new(x.clone(),c[0].clone()));}
        h=dq(h,&Q::from(sylvester(&a,&b)));
    }
    h
}

type M=[i32;4];
#[derive(Clone)]
struct Term {m:M,q:Q}
type MP=Vec<Term>;
struct Entry {p:MP,s:i32}
struct Job {i:usize,j:usize,s:i32,m:M}
fn degree(a:M)->i32 {a.iter().sum()}
fn order(a:M,b:M,lex:bool)->Ordering {
    if lex {return a.cmp(&b);}
    degree(a).cmp(&degree(b)).then_with(||b.iter().rev().cmp(a.iter().rev()))
}
fn divides(a:M,b:M)->bool {(0..4).all(|i|a[i]<=b[i])}
fn sep(a:M,b:M,op:i32)->M {
    std::array::from_fn(|i|match op{0=>a[i]+b[i],1=>a[i]-b[i],_=>a[i].max(b[i])})
}
fn translate(a:&[Term],m:M,c:&Q)->MP {
    a.iter().map(|x|Term{m:sep(x.m,m,0),q:x.q.mul(c)}).collect()
}
fn merge(a:&[Term],b:&[Term],lex:bool)->MP {
    let(mut i,mut j)=(0,0);let mut r=Vec::with_capacity(a.len()+b.len());
    while i<a.len()&&j<b.len(){
        let(x,y)=(&a[i],&b[j]);
        match order(x.m,y.m,lex){
            Ordering::Greater=>{r.push(x.clone());i+=1;},
            Ordering::Less=>{r.push(y.clone());j+=1;},
            Ordering::Equal=>{let q=x.q.add(&y.q);if !q.n.zero(){r.push(Term{m:x.m,q});}i+=1;j+=1;},
        }
    }
    r.extend_from_slice(&a[i..]);r.extend_from_slice(&b[j..]);r
}
fn prim_mp(a:MP)->MP {
    let d=a.iter().fold(Z::new(1),|d,x|d.lcm(&x.q.d));
    let p=primitive(a.iter().map(|x|x.q.n.mul(&d.div(&x.q.d))).collect());
    a.into_iter().zip(p).map(|(x,z)|Term{m:x.m,q:Q::from(z)}).collect()
}
fn normal(mut p:MP,b:&[Entry],lex:bool,mut s:i32,k:usize)->Entry {
    let mut r=Vec::new();let mut i=0;
    while i<p.len(){
        let a=&p[i];i+=1;
        if let Some((_,e))=b.iter().enumerate().find(|(j,x)|*j!=k&&divides(x.p[0].m,a.m)){
            let t=&e.p[0];let d=sep(a.m,t.m,1);s=s.max(e.s+degree(d));
            p=merge(&p[i..],&translate(&e.p[1..],d,&a.q.div(&t.q).neg()),lex);i=0;
        }else{r.push(a.clone());}
    }
    Entry{p:r,s}
}
fn install(bs:&mut Vec<Entry>,qs:&mut Vec<Job>,p:MP,s:i32){
    let j=bs.len();let b=p[0].m;
    for(i,e)in bs.iter().enumerate(){
        let a=e.p[0].m;let m=sep(a,b,2);let h=degree(m)+(e.s-degree(a)).max(s-degree(b));
        let k=qs.partition_point(|j|j.s<=h);qs.insert(k,Job{i,j,s:h,m});
    }
    bs.push(Entry{p:prim_mp(p),s});
}
fn key(i:usize,j:usize)->(usize,usize){(i.min(j),i.max(j))}
fn basis(gs:Vec<MP>,lex:bool)->Vec<MP>{
    let(mut bs,mut qs,mut done)=(Vec::new(),Vec::new(),std::collections::HashSet::new());
    for mut f in gs{
        f.sort_by(|a,b|order(b.m,a.m,lex));let s=f.iter().map(|x|degree(x.m)).max().unwrap();install(&mut bs,&mut qs,f,s);
    }
    while !qs.is_empty(){
        let j=qs.remove(0);let (x,y)=(&bs[j.i].p,&bs[j.j].p);let(a,b)=(&x[0],&y[0]);
        let skip=degree(a.m)+degree(b.m)==degree(j.m)||bs.iter().enumerate().any(|(k,x)|
            k!=j.i&&k!=j.j&&done.contains(&key(k,j.i))&&done.contains(&key(k,j.j))&&divides(x.p[0].m,j.m));
        done.insert((j.i,j.j));if skip{continue;}
        let d=a.q.n.gcd(&b.q.n);
        let p=prim_mp(merge(&translate(&x[1..],sep(j.m,a.m,1),&Q::from(b.q.n.div(&d))),
                            &translate(&y[1..],sep(j.m,b.m,1),&Q::from(a.q.n.neg().div(&d))),lex));
        let r=normal(p,&bs,lex,j.s,usize::MAX);
        if r.p.is_empty(){continue;}
        if degree(r.p[0].m)==0{return vec![vec![Term{m:[0;4],q:Q::int(1)}]];}
        install(&mut bs,&mut qs,r.p,r.s);
    }
    let ms:Vec<Entry>=bs.iter().enumerate().filter(|(i,x)|{
        let a=x.p[0].m;!bs.iter().enumerate().any(|(j,y)|{let b=y.p[0].m;*i!=j&&divides(b,a)&&(j<*i||a!=b)})
    }).map(|(_,x)|Entry{p:x.p.clone(),s:x.s}).collect();
    let mut out:Vec<MP>=ms.iter().enumerate().map(|(i,r)|{
        let mut p=normal(r.p.clone(),&ms,lex,r.s,i).p;let c=p[0].q.clone();for x in &mut p{x.q=x.q.div(&c);}p
    }).collect();
    out.sort_by(|a,b|order(b[0].m,a[0].m,lex));out
}
fn row(s:&str)->MP {
    s.split_whitespace().map(|x|{
        let(m,c)=x.split_once(':').unwrap();let mut e=[0;4];for(i,b)in m.bytes().enumerate(){e[i]=i32::from(b-b'0');}
        Term{m:e,q:Q::int(c.parse::<i64>().unwrap())}
    }).collect()
}
fn groebner()->i64 {
    let f: [&[&str]; 3] = [
        &["1000:1 0100:1 0010:1 0001:1","1100:1 0110:1 1001:1 0011:1","1110:1 1101:1 1011:1 0111:1","1111:1 0000:-1"],
        &["1000:1 0100:2 0010:2 0001:2 0000:-1","2000:1 0200:2 0020:2 0002:2 1000:-1","1100:2 0110:2 0011:2 0100:-1","0200:1 1010:2 0101:2 0010:-1"],
        &["20:1 02:1 00:-1","20:2 11:1 02:3 00:-2"][..],
    ];
    let mut h=17;
    for (i,fs) in f.iter().enumerate(){
        let b=basis(fs.iter().map(|x|row(x)).collect(),i==2);h=mix(h,b.len() as i64);
        for p in b{h=mix(h,p.len() as i64);for x in p{for &e in &x.m[..fs.len()]{h=mix(h,i64::from(e));}h=dq(h,&x.q);}}
    }
    h
}
fn main(){
    let fs:[fn()->i64;3]=[sturm,gcd_resultant,groebner];let(mut times,mut sums)=([0;3],[0;3]);
    for (i,f) in fs.into_iter().enumerate(){let t=Instant::now();sums[i]=f();times[i]=t.elapsed().as_nanos();}
    println!("{} {} {} {} {} {}",times[0],times[1],times[2],sums[0],sums[1],sums[2]);
}
