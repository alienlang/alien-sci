// Native Rust port of conflict-set hulls, exterior-cell cavities and barycentric walks.
use std::collections::{BTreeMap, HashMap, HashSet};
use std::time::Instant;

type Point = [f64; 3];
type Cell = [i32; 4];
struct Mesh { cells: Vec<Cell>, adj: Vec<i32> }

fn step(s: &mut u32) -> u32 {
    *s = s.wrapping_mul(1664525).wrapping_add(1013904223); *s
}
fn cloud(n: usize, mut s: u32, mix: bool, query: bool) -> Vec<Point> {
    let mut p = Vec::with_capacity(n);
    while p.len() < n {
        let [x,y,z] = std::array::from_fn(|_| (step(&mut s)>>23) as i32-256);
        let bx = x.abs()<=212 && y.abs()<=130 && z.abs()<=100;
        if mix && !(if p.len()%4==0 {bx} else {4*x*x+9*y*y+16*z*z<=200000}) {continue;}
        p.push([x,y,z].map(|v| if query {v as f64*0.625+0.03125} else {v as f64}));
    }
    p
}
fn at(p: &[Point], i: i32) -> Point { p[i as usize] }
fn sub(a: Point,b: Point) -> Point {[a[0]-b[0],a[1]-b[1],a[2]-b[2]]}
fn cross(a: Point,b: Point) -> Point {[a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0]]}
fn dot(a: Point,b: Point) -> f64 {(a[0]*b[0]+a[1]*b[1])+a[2]*b[2]}
fn det(a: Point,b: Point,c: Point) -> f64 {dot(a,cross(b,c))}
fn orient(p: &[Point],a: i32,b: i32,c: i32,q: Point) -> f64 {
    let o=at(p,a);det(sub(at(p,b),o),sub(at(p,c),o),sub(q,o))
}
fn sign(x: f64) -> i32 {(x>0.0) as i32-(x<0.0) as i32}
fn seed(p: &[Point]) -> Cell {
    let o=p[0];
    let b=(1..p.len() as i32).find(|&i|at(p,i)!=o).unwrap();
    let c=(1..p.len() as i32).find(|&i|cross(sub(at(p,b),o),sub(at(p,i),o))!=[0.0;3]).unwrap();
    let d=(1..p.len() as i32).find(|&i|orient(p,0,b,c,at(p,i))!=0.0).unwrap();
    if orient(p,0,b,c,at(p,d))>0.0 {[0,b,c,d]} else {[0,c,b,d]}
}
fn side([a,b,c,d]: Cell,i: usize) -> Cell {
    match i {0=>[b,c,d,-1],1=>[a,d,c,-1],2=>[a,b,d,-1],_=>[a,c,b,-1]}
}
fn edge(a: i32,b: i32) -> i64 {i64::from(a)*524288+i64::from(b)}
fn face([a,b,c,_]: Cell) -> i64 {
    let lo=a.min(b).min(c);let hi=a.max(b).max(c);
    i64::from(lo)*274877906944+edge(a+b+c-lo-hi,hi)
}
fn assign(p: &[Point], f: &mut [Cell], link: &mut [i32], mut xs: i32, pivot: i32) {
    for t in f.iter_mut() {
        let [a,b,c,_]=*t;let mut rest=-1;
        while xs>=0 {
            let i=xs as usize;xs=link[i];if i as i32==pivot{continue;}
            if orient(p,a,b,c,p[i])>0.0 {link[i]=t[3];t[3]=i as i32;} else {link[i]=rest;rest=i as i32;}
        }
        xs=rest;if xs<0{break;}
    }
    f.reverse();
}
fn hull(p: &[Point]) -> Mesh {
    let s=seed(p);let mut f=vec![side(s,3),side(s,2),side(s,1),side(s,0)];
    let mut link=vec![-1;p.len()];let mut xs=-1;
    for (i,v) in link.iter_mut().enumerate(){if !s.contains(&(i as i32)){*v=xs;xs=i as i32;}}
    assign(p,&mut f,&mut link,xs,-1);
    while let Some(pivot)=f.iter().find(|t|t[3]>=0).map(|t|t[3]) {
        let mut keep=Vec::with_capacity(f.len());let mut rim=BTreeMap::new();let mut orphans=-1;
        for t in f.drain(..) {
            let [a,b,c,mut i]=t;
            if orient(p,a,b,c,at(p,pivot))<=0.0 {keep.push(t);continue;}
            for (x,y) in [(a,b),(b,c),(c,a)] {if rim.remove(&edge(y,x)).is_none(){rim.insert(edge(x,y),[x,y,pivot,-1]);}}
            while i>=0 {let j=link[i as usize];link[i as usize]=orphans;orphans=i;i=j;}
        }
        f.extend(rim.into_values().rev());f.extend(keep.into_iter().rev());assign(p,&mut f,&mut link,orphans,pivot);
    }
    Mesh{cells:f,adj:Vec::new()}
}
fn priority<const N: usize>(ids: [i32;N],v: [i32;N]) -> i32 {
    let mut best=i32::MAX;let mut s=0;
    for (i,x) in ids.into_iter().zip(v) {if i<best&&x!=0{best=i;s=x;}}
    s
}
fn disk(p: &[Point],[i,j,k,_]: Cell,q: i32) -> i32 {
    let o=at(p,q);let [a,b,c]=[i,j,k].map(|x|sub(at(p,x),o));let n=cross(sub(b,a),sub(c,a));
    let axis=if n[0]!=0.0{0}else if n[1]!=0.0{1}else{2};
    let [ab,bc,ca]=[cross(a,b)[axis],cross(b,c)[axis],cross(c,a)[axis]];
    let t=sign(ab+bc+ca);let s=sign(dot(a,a)*bc+dot(b,b)*ca+dot(c,c)*ab);
    t*if s!=0{s}else{priority([i,j,k,q],[sign(bc),sign(ca),sign(ab),-t])}
}
fn conflict(p: &[Point],t: Cell,q: i32) -> bool {
    let [i,j,k,l]=t;let o=at(p,q);
    if l<0 {let s=orient(p,i,j,k,o);return s>0.0||(s==0.0&&disk(p,t,q)>0);}
    let [a,b,c,d]=t.map(|x|sub(at(p,x),o));
    let v=(dot(a,a)*det(b,c,d)-dot(b,b)*det(a,c,d))+(dot(c,c)*det(a,b,d)-dot(d,d)*det(a,b,c));
    if v!=0.0 {return v>0.0;}
    priority([i,j,k,l,q],[-sign(orient(p,j,k,l,o)),sign(orient(p,i,k,l,o)),
        -sign(orient(p,i,j,l,o)),sign(orient(p,i,j,k,o)),-sign(orient(p,i,j,k,at(p,l)))])>0
}
fn join(p: &[Point],[a,b,c,_]: Cell,q: i32) -> Cell {
    if a<0 {[c,q,b,-1]} else if b<0 {[q,c,a,-1]} else if c<0 {[q,a,b,-1]}
    else {assert!(orient(p,a,c,b,at(p,q))>0.0);[a,c,b,q]}
}
fn delaunay(p: &[Point]) -> Mesh {
    let s=seed(p);let mut ts=vec![s,side(s,0),side(s,1),side(s,2),side(s,3)];
    let mut seen=HashSet::new();let mut ids=Vec::new();let mut state=73244475;
    for (i,v) in p.iter().enumerate() {if seen.insert(v.map(|x|x.to_bits())){ids.push(i as i32);}}
    for i in (1..ids.len()).rev(){let j=step(&mut state) as usize%(i+1);ids.swap(i,j);}
    let mut keep=Vec::new();
    for q in ids {
        if s.contains(&q){continue;}
        let mut rim=BTreeMap::new();keep.clear();
        for t in ts.drain(..) {
            if !conflict(p,t,q) {keep.push(t);continue;}
            for i in 0..4 {let f=side(t,i);let k=face(f);if rim.remove(&k).is_none(){rim.insert(k,f);}}
        }
        assert!(!rim.is_empty());ts.extend(rim.into_values().rev().map(|f|join(p,f,q)));ts.extend(keep.iter().rev());
    }
    ts.reverse();ts.retain(|t|t[3]>=0);
    let mut r=HashMap::new();let mut adj=vec![-1;ts.len()*4];
    for j in 0..adj.len() {
        let k=face(side(ts[j/4],j%4));
        if let Some(i)=r.insert(k,j){adj[j]=(i/4) as i32;adj[i]=(j/4) as i32;}
    }
    Mesh{cells:ts,adj}
}
fn exit(p: &[Point],t: Cell,q: Point) -> Option<usize> {
    (0..4).find(|&i|{let [a,b,c,_]=side(t,i);orient(p,a,b,c,q)>0.0})
}
fn locate(p: &[Point],m: &Mesh,q: Point,mut i: usize) -> usize {
    let mut prev=-2;
    for _ in 0..m.cells.len().min(128) {
        let Some(f)=exit(p,m.cells[i],q) else {return i};
        let next=m.adj[i*4+f];if next<0||next==prev||next==i as i32{break;}prev=i as i32;i=next as usize;
    }
    m.cells.iter().position(|&t|exit(p,t,q).is_none()).unwrap()
}
fn add(s: u32,v: i32) -> u32 {(s^v as u32).wrapping_mul(16777619)}
fn mesh_hash(m: &Mesh) -> u32 {
    let n=if m.adj.is_empty(){3}else{4};
    m.cells.iter().flat_map(|x|x[..n].iter()).chain(&m.adj).fold(2166136261,|h,&v|add(h,v))
}
fn walk(p: &[Point],m: &Mesh,qs: &[Point]) -> u32 {
    let mut i=0;let mut h=2166136261;
    for &q in qs {
        i=locate(p,m,q,i);h=add(h,i as i32);let [a,b,c,d]=m.cells[i].map(|j|sub(at(p,j),q));
        let [u,v,w,x]=[det(b,c,d),-det(a,c,d),det(a,b,d),-det(a,b,c)];let den=(u+v)+(w+x);
        for y in [u,v,w,x]{h=add(h,(0.5+1e6*(y/den)) as i32);}
    }
    h
}
fn main() {
    let (a,b,q)=(cloud(20000,1703019,true,false),cloud(2000,12345,false,false),cloud(20000,722228,false,true));
    let t=Instant::now();let h=hull(&a);let u=Instant::now();let m=delaunay(&b);let v=Instant::now();let hq=walk(&b,&m,&q);let w=Instant::now();
    println!("{} {} {} {}:{} {}:{} {}",(u-t).as_nanos(),(v-u).as_nanos(),(w-v).as_nanos(),h.cells.len(),mesh_hash(&h),m.cells.len(),mesh_hash(&m),hq);
}
