// Exact orthogonal specialization of the interval, slab and caliper sweeps.
use std::collections::HashMap;
use std::time::Instant;
type P = [i64; 2];
type Ring = Vec<P>;
type Poly = Vec<Ring>;
type Piece = (P, P);
type Edge = (P, P, i64, usize);
fn add(a: P,b: P) -> P {[a[0]+b[0],a[1]+b[1]]}
fn sub(a: P,b: P) -> P {[a[0]-b[0],a[1]-b[1]]}
fn det(a: P,b: P) -> i64 {a[0]*b[1]-a[1]*b[0]}
fn dot(a: P,b: P) -> i64 {a[0]*b[0]+a[1]*b[1]}
fn turn(a: P,b: P,c: P) -> i64 {det(sub(b,a),sub(c,b))}
fn heading(a: P,b: P) -> usize {
    if b[0]>a[0] {0} else if b[0]<a[0] {2} else if b[1]<a[1] {1} else {3}
}
fn sides(r: &[P]) -> impl Iterator<Item=(P,P)> + '_ {
    r.iter().copied().zip(r.iter().copied().cycle().skip(1))
}
fn gear(n: i64,s: i64,dx: i64,dy: i64) -> Ring {
    let mut r=Vec::new();
    for k in 0..4 {
        let mut emit=|x: i64, y: i64| r.push(add([[x,y],[-y,x],[-x,-y],[y,-x]][k],[dx,dy]));
        emit(-80,-80);
        for i in 0..n-i64::from(k==3) {
            let k=k as i64;
            let x=-68+18*i; let z=x+7+(s+k+i)%5; let y=-83-(s+k*3+i*5)%13;
            emit(x,-80);emit(x,y);emit(z,y);emit(z,-80);
        }
    }
    r
}
fn hole(x:i64,y:i64,n:i64) -> Ring {vec![[x,y],[x,y+n],[x+n,y+n],[x+n,y]]}
fn edges(poly:&[Ring],g:usize) -> impl Iterator<Item=Edge> + '_ {
    poly.iter().flat_map(|r| sides(r)).filter_map(move |(a,b)| {
        if a<b {Some((a,b,1,g))} else if b<a {Some((b,a,-1,g))} else {None}
    })
}
fn interior(a:P,b:P,v:P,ps:&mut Ring) {if a<v && v<b {ps.push(v);}}
fn split(e:Edge,f:Edge,x:&mut Ring,y:&mut Ring) {
    let (a,b,_,_)=e;let (c,d,_,_)=f;
    let k=usize::from(a[0]==b[0]);let h=usize::from(c[0]==d[0]);
    if k==h {
        if a[1-k]==c[1-k] {
            interior(a,b,c,x); interior(a,b,d,x); interior(c,d,a,y); interior(c,d,b,y);
        }
    } else {
        let z=if k==1 {[a[0],c[1]]} else {[c[0],a[1]]};
        if a<=z && z<=b && c<=z && z<=d {interior(a,b,z,x);interior(c,d,z,y);}
    }
}
fn filled(op:usize,a:i64,b:i64)->bool {
    match op {0=>a!=0||b!=0,1=>a!=0&&b!=0,_=>a!=0&&b==0}
}
fn boundary(mut ps:Vec<Piece>,es:&[Edge],op:usize)->Vec<Piece> {
    ps.sort_unstable();ps.dedup();
    let mut out=Vec::new();
    for (a,b) in ps {
        let k=usize::from(a[0]==b[0]); let u=a[k]+b[k];let v=a[1-k]+b[1-k];
        let mut w=[0,0]; let mut jump=[0,0];
        for &(c,d,s,g) in es {
            if 2*c[k]<=u && u<2*d[k] {
                let y=2*c[1-k];
                if y==v {jump[g]+=s;} else if (y<v)!=(k==1) {w[g]+=s;}
            }
        }
        let r=filled(op,w[0],w[1]);let l=filled(op,w[0]+jump[0],w[1]+jump[1]);
        if l!=r {out.push(if l {(a,b)} else {(b,a)});}
    }
    out
}
fn link(bs:Vec<Piece>)->Poly {
    let mut g:HashMap<P,Vec<usize>>=HashMap::new();
    for (i,(a,_)) in bs.iter().enumerate() {g.entry(*a).or_default().push(i);}
    let mut seen=vec![false;bs.len()];let mut out=Vec::new();
    for i in 0..bs.len() {
        if seen[i] {continue;}
        let mut cycle=Vec::new();let mut j=i;
        while !seen[j] {
            seen[j]=true;let (a,b)=bs[j];cycle.push(a);
            j=*g[&b].iter().min_by_key(|&&k| (heading(b,bs[k].1)+4-heading(b,a))%4).unwrap();
        }
        assert_eq!(i,j);
        let n=cycle.len();
        out.push((0..n).filter(|&i| turn(cycle[(i+n-1)%n],cycle[i],cycle[(i+1)%n])!=0).map(|i| cycle[i]).collect());
    }
    out
}
fn overlay(p:&[Ring],q:&[Ring],op:usize)->Poly {
    let mut es: Vec<_>=edges(p,0).chain(edges(q,1)).collect(); es.sort_unstable();
    let mut cuts: Vec<_>=es.iter().map(|&(a,b,_,_)|vec![a,b]).collect();
    let mut active: Vec<usize>=Vec::new();
    for i in 0..es.len() {
        active.retain(|&j| es[j].1[0]>=es[i].0[0]);
        let (prior,next)=cuts.split_at_mut(i);
        for &j in &active {split(es[i],es[j],&mut next[0],&mut prior[j]);}
        active.push(i);
    }
    let mut ps=Vec::new();
    for mut list in cuts {
        list.sort_unstable();list.dedup();
        ps.extend(list.windows(2).map(|v|(v[0],v[1])));
    }
    link(boundary(ps,&es,op))
}
fn area2(p:&[Ring])->i64 {p.iter().flat_map(|r| sides(r)).map(|(a,b)|det(a,b)).sum()}
fn tri(p:&[Ring])->Poly {
    let p=overlay(p,&[],0);let es:Vec<_>=edges(&p,0).collect();
    let mut xs:Vec<_>=es.iter().flat_map(|&(a,b,_,_)|[a[0],b[0]]).collect();xs.sort_unstable();xs.dedup();
    let mut out=Vec::new();
    for x in xs.windows(2) {
        let a=x[0];let b=x[1];
        let mut ys:Vec<_>=es.iter().filter(|&&(c,d,_,_)|2*c[0]<a+b && a+b<2*d[0]).map(|e|e.0[1]).collect();
        ys.sort_unstable();assert_eq!(ys.len()%2,0);
        for y in ys.chunks_exact(2) {
            let c=y[0];let d=y[1];out.push(vec![[a,c],[b,c],[b,d]]);out.push(vec![[a,c],[b,d],[a,d]]);
        }
    }
    out
}
fn buffer(p:&[Ring],d:i64)->Poly {
    let p=overlay(p,&[],0);let mut patches=Vec::new();
    for r in &p {
        let shifts:Vec<_>=sides(r).map(|(a,b)|[[0,-d],[-d,0],[0,d],[d,0]][heading(a,b)]).collect();
        for (i,(a,b)) in sides(r).enumerate() {
            let u=shifts[i];let v=shifts[(i+1)%r.len()];let x=add(a,u);let y=add(b,u);
            patches.push(if d>0 {vec![a,x,y,b]}else{vec![a,b,y,x]});
            if d*det(u,v)>0 {
                let z=add(y,v);let w=add(b,v);
                patches.push(if d>0 {vec![b,y,z,w]} else {vec![w,z,y,b]});
            }
        }
    }
    overlay(&p,&patches,if d>0 {0} else {2})
}
fn chain(ps:impl Iterator<Item=P>)->Ring {
    let mut h=Vec::new();
    for p in ps {
        while h.len()>=2 && turn(h[h.len()-2],h[h.len()-1],p)<=0 {h.pop();}
        h.push(p);
    }
    h.pop();h
}
fn box_area(p:&[Ring])->i64 {
    let mut ps:Vec<_>=p.iter().flatten().copied().collect();ps.sort_unstable();ps.dedup();
    let mut h=chain(ps.iter().copied());h.extend(chain(ps.iter().rev().copied()));
    let mut pos=[0,0,0];let mut bn=0;let mut bd=1;
    for (i,(a,b)) in sides(&h).enumerate() {
        let u=sub(b,a);let v=[-u[1],u[0]];let mut s=[0,0,0];
        for (j,d) in [[-u[0],-u[1]],u,v].into_iter().enumerate() {
            let mut k=pos[j]; let val=|k:usize|dot(d,h[k]);
            if i==0 {for z in 0..h.len() {if val(z)>val(k) {k=z;}}}
            while val((k+1)%h.len())>=val(k) {k=(k+1)%h.len();}
            pos[j]=k;s[j]=val(k);
        }
        let n=(s[0]+s[1])*(s[2]-dot(v,a));let d=dot(u,u);
        if i==0||n*bd<bn*d {bn=n;bd=d;}
    }
    (1000*bn+bd/2)/bd
}
fn main() {
    let t0=Instant::now(); let mut a=0;let mut b=0;let mut c=0;
    for i in 0..50 {
        let x=[gear(4,i,0,0)];let y=[gear(4,i+31,10+i%15,i%19-7)];
        for (j,k) in [1,17,31].into_iter().enumerate() {a+=k*area2(&overlay(&x,&y,j));}
    }
    let t1=Instant::now();
    for i in 0..200 {
        let n=9+i%6;let v=tri(&[gear(7,i,0,0),hole(-44,-37,n),hole(-44,23,n),hole(29,-37,n),hole(29,23,n)]);
        b+=area2(&v)+251*v.len() as i64;
    }
    let t2=Instant::now();
    for i in 0..200 {let v=buffer(&[gear(4,i,0,0)],if i%2==0 {1}else{-1});c+=area2(&v)+101*box_area(&v);}
    println!("{} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),t2.elapsed().as_nanos(),a,b,c);
}
