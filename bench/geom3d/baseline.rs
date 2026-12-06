//! Standalone native Rust reference for the three fixed geometry workloads.
use std::collections::HashMap;
use std::time::Instant;

#[derive(Clone, Copy)]
struct P(f64, f64, f64);
type Face = [usize; 3];
type Mesh = (Vec<P>, Vec<Face>);
impl P {
    fn add(self, b: P) -> P { P(self.0+b.0, self.1+b.1, self.2+b.2) }
    fn sub(self, b: P) -> P { P(self.0-b.0, self.1-b.1, self.2-b.2) }
    fn mul(self, s: f64) -> P { P(self.0*s, self.1*s, self.2*s) }
    fn dot(self, b: P) -> f64 { (self.0*b.0+self.1*b.1)+self.2*b.2 }
    fn cross(self, b: P) -> P { P(self.1*b.2-self.2*b.1, self.2*b.0-self.0*b.2, self.0*b.1-self.1*b.0) }
    fn norm(self) -> f64 { self.dot(self).sqrt() }
}

fn outside(a: P, b: P, c: P, d: P) -> bool {
    let (u, v, w) = (b.sub(a), c.sub(a), d.sub(a));
    let s = u.cross(v).dot(w);
    if s.abs() > 1e-12 { return s > 0.; }
    let lift = |p:P| [(p.0*8388608.) as i128,(p.1*8388608.) as i128,(p.2*8388608.) as i128];
    let ([x,y,z],[a,b,c],[j,k,l]) = (lift(u),lift(v),lift(w));
    (y*c-z*b)*j+(z*a-x*c)*k+(x*b-y*a)*l > 0
}
fn compact(ps: &[P], fs: Vec<Face>) -> Mesh {
    let mut ids=vec![usize::MAX;ps.len()];
    let mut out=Vec::new();
    let faces=fs.into_iter().map(|f|f.map(|v|{
        if ids[v]==usize::MAX { ids[v]=out.len(); out.push(ps[v]); }
        ids[v]
    })).collect();
    (out,faces)
}
fn hull(ps: &[P]) -> Mesh {
    let face=|a:usize,b:usize,c:usize,d:usize| if outside(ps[a],ps[b],ps[c],ps[d]) {[b,a,c]} else {[a,b,c]};
    let mut fs=vec![face(0,1,2,3),face(0,3,1,2),face(0,2,3,1),face(1,3,2,0)];
    let mut rim=Vec::new();
    for i in 4..ps.len() {
        rim.clear();
        fs.retain(|&[a,b,c]|{
            if outside(ps[a],ps[b],ps[c],ps[i]) { rim.extend([(a,b),(b,c),(c,a)]); false }
            else { true }
        });
        for &(a,b) in &rim { if !rim.contains(&(b,a)) { fs.push([a,b,i]); } }
    }
    compact(ps,fs)
}

const N:usize=65;
const PL:usize=N*N;
const OFF:[usize;8]=[0,1,1+N,N,PL,PL+1,PL+1+N,PL+N];
const CA:[usize;12]=[0,1,2,3,4,5,6,7,0,1,2,3];
const CB:[usize;12]=[1,2,3,0,5,6,7,4,4,5,6,7];
const FC:[[usize;4];6]=[[0,3,2,1],[4,5,6,7],[0,1,5,4],[3,7,6,2],[0,4,7,3],[1,2,6,5]];
const FE:[[usize;4];6]=[[3,2,1,0],[4,5,6,7],[0,9,4,8],[11,6,10,2],[8,7,11,3],[1,10,5,9]];
const FM:[usize;12]=[5,33,9,17,6,34,10,18,20,36,40,24];
fn point(i:usize) -> P {
    P(-1.403+(1.397+1.403)/64.*(i%N) as f64,-1.391+(1.409+1.391)/64.*((i/N)%N) as f64,-1.407+(1.393+1.407)/64.*(i/PL) as f64)
}
fn field(p:P) -> f64 {
    let (x,y,z)=(p.0.abs()-1.,p.1.abs()-0.45,p.2.abs()-1.);
    (P(x.max(0.),y.max(0.),z.max(0.)).norm()+0f64.min(x.max(y.max(z)))).max(0.65-p.norm())
}
fn contours(s:[f64;8]) -> [usize;12] {
    let mut next=[usize::MAX;12];
    for (c,e) in FC.iter().zip(FE) {
        let [a,b,c0,d]=c.map(|j| s[j]<0.);
        if a==c0 && b==d && a!=b {
            let mut arc=|i:usize,j:usize,enter:bool| if enter { next[i]=j; } else { next[j]=i; };
            if s[c[0]]*s[c[2]]>=s[c[1]]*s[c[3]] {arc(e[0],e[1],!a);arc(e[2],e[3],!c0);}
            else {arc(e[3],e[0],!d);arc(e[1],e[2],!b);}
        }else{
            let (mut start,mut end)=(usize::MAX,usize::MAX);
            for j in 0..4 {
                let (x,y)=(s[c[j]]<0.,s[c[(j+1)&3]]<0.);
                if !x&&y { start=e[j]; } if x&&!y { end=e[j]; }
            }
            if start!=usize::MAX { next[start]=end; }
        }
    }
    next
}
fn weld(mut a:usize,mut b:usize,s:&[f64],ids:&mut[usize],ps:&mut Vec<P>) -> usize {
    if a>b { std::mem::swap(&mut a,&mut b); }
    let k=3*a+match b-a {1=>0,N=>1,_=>2};
    if ids[k]==usize::MAX {
        let (u,v,x,y)=(point(a),point(b),s[a].abs(),s[b].abs());
        ids[k]=ps.len();ps.push(u.add(v.sub(u).mul(x/(x+y))));
    }
    ids[k]
}
fn fan(ps:&mut Vec<P>,fs:&mut Vec<Face>,es:&[usize],vs:&[usize]) {
    let n=es.len();
    assert!(n>=3);
    for r in 0..n {
        if (2..n-1).all(|j| FM[es[r]]&FM[es[(r+j)%n]]==0) {
            for j in 1..n-1 { fs.push([vs[r],vs[(r+j)%n],vs[(r+j+1)%n]]); }
            return;
        }
    }
    let c=ps.len();let p=vs.iter().fold(P(0.,0.,0.),|p,&v|p.add(ps[v]));ps.push(p.mul(1./n as f64));
    for j in 0..n { fs.push([c,vs[j],vs[(j+1)%n]]); }
}
fn cubes() -> Mesh {
    let samples:Vec<_>=(0..N*PL).map(|i|field(point(i))).collect();
    let mut ids=vec![usize::MAX;3*N*PL];
    let (mut ps,mut fs)=(Vec::new(),Vec::new());
    for z in 0..64 { for y in 0..64 { for x in 0..64 {
        let i=z*PL+y*N+x;
        let s=OFF.map(|j|samples[i+j]);
        let neg=s.iter().filter(|&&v| v<0.).count();
        if neg==0 || neg==8 {continue;}
        let mut next=contours(s);
        for e in 0..12 {
            if next[e]==usize::MAX {continue;}
            let (mut es,mut vs,mut n,mut j)=([0;12],[0;12],0,e);
            loop {
                es[n]=j;vs[n]=weld(i+OFF[CA[j]],i+OFF[CB[j]],&samples,&mut ids,&mut ps);n+=1;
                let k=std::mem::replace(&mut next[j],usize::MAX);j=k;
                if j==e {break;}
            }
            fan(&mut ps,&mut fs,&es[..n],&vs[..n]);
        }
    }}}
    (ps,fs)
}

fn sphere() -> Mesh {
    let t=(1.+5f64.sqrt())/2.;let a=1./(1.+t*t).sqrt();let b=t*a;
    let mut ps=vec![P(-a,b,0.),P(a,b,0.),P(-a,-b,0.),P(a,-b,0.),P(0.,-a,b),P(0.,a,b),P(0.,-a,-b),P(0.,a,-b),P(b,0.,-a),P(b,0.,a),P(-b,0.,-a),P(-b,0.,a)];
    let mut fs=vec![[0,11,5],[0,5,1],[0,1,7],[0,7,10],[0,10,11],[1,5,9],[5,11,4],[11,10,2],[10,7,6],[7,1,8],[3,9,4],[3,4,2],[3,2,6],[3,6,8],[3,8,9],[4,9,5],[2,4,11],[6,2,10],[8,6,7],[9,8,1]];
    for _ in 0..4 {
        let mut ids=HashMap::new();let mut out=Vec::with_capacity(4*fs.len());
        let mut mid=|a:usize,b:usize| *ids.entry((a.min(b),a.max(b))).or_insert_with(||{
            let v=ps[a].add(ps[b]);let i=ps.len();ps.push(v.mul(1./v.norm()));i
        });
        for [a,b,c] in fs {let (u,v,w)=(mid(a,b),mid(b,c),mid(c,a));out.extend([[a,u,w],[b,v,u],[c,w,v],[u,v,w]]);}
        fs=out;
    }
    (ps,fs)
}
type Q=[f64;10];
fn plus(a:Q,b:Q)->Q { std::array::from_fn(|i|a[i]+b[i]) }
fn plane(a:P,b:P,c:P)->Q {
    let n=b.sub(a).cross(c.sub(a));let p=n.mul(1./n.norm());let P(x,y,z)=p;let w=-p.dot(a);
    [x*x,x*y,x*z,x*w,y*y,y*z,y*w,z*z,z*w,w*w]
}
fn cost(q:&Q,P(x,y,z):P)->f64 {
    let u=x*(q[0]*x+2.*(q[3]+(q[1]*y+q[2]*z)));
    let v=y*(q[4]*y+2.*(q[6]+q[5]*z));let w=z*(q[7]*z+2.*q[8]);
    ((u+v)+(w+q[9])).max(0.)
}
fn optimum(q:&Q)->Option<P> {
    let [a,b,c,g,d,e,h,f,i,_]=*q;
    let u=P(d*f-e*e,c*e-b*f,b*e-c*d);let v=P(u.1,a*f-c*c,b*c-a*e);let w=P(u.2,v.2,a*d-b*b);
    let det=P(a,b,c).dot(u);let tr=(a+d)+f;let p=P(g,h,i);
    (det>1e-13*((tr*tr)*tr)).then(|| P(u.dot(p),v.dot(p),w.dot(p)).mul(-1./det))
}
fn line(q:&Q,a:P,b:P)->P {
    let m=a.add(b).mul(0.5);let (x,y,z)=(cost(q,a),cost(q,b),cost(q,m));let d=2.*(x+y-2.*z);
    if d<=0. {if z<=x.min(y) {m} else if x<y {a} else {b}}
    else {a.add(b.sub(a).mul(((4.*z-(3.*x+y))/(-2.*d)).clamp(0.,1.)))}
}
type Ring=Vec<Vec<(usize,usize)>>;
fn upright(ps:&[P],ring:&Ring,p:P,u:usize,v:usize)->bool {
    ring[u].iter().all(|&(a,b)|{
        if a==v||b==v {return true;}
        let n=ps[a].sub(ps[u]).cross(ps[b].sub(ps[u]));let m=ps[a].sub(p).cross(ps[b].sub(p));
        n.dot(m)>1e-12*n.dot(n)
    })
}
fn qem((mut ps,mut fs):Mesh)->Mesh {
    let mut qs=vec![[0.;10];ps.len()];
    for &[a,b,c] in &fs {let p=plane(ps[a],ps[b],ps[c]);for i in [a,b,c] {qs[i]=plus(qs[i],p);}}
    while fs.len()>512 {
        let mut ring=vec![Vec::new();ps.len()];
        for &[a,b,c] in &fs {ring[a].push((b,c));ring[b].push((c,a));ring[c].push((a,b));}
        let mut cand=Vec::new();
        for (a,ns) in ring.iter().enumerate() {for &(b,_) in ns {
            if a>=b || ns.iter().filter(|&&(v,_)|ring[b].iter().any(|&(w,_)|v==w)).count()!=2 {continue;}
            let q=plus(qs[a],qs[b]);let (x,y)=(ps[a],ps[b]);let mut best=f64::INFINITY;let mut p=x;
            for t in [optimum(&q),Some(line(&q,x,y)),Some(y),Some(x)].into_iter().flatten() {
                let z=cost(&q,t);
                if z<best&&upright(&ps,&ring,t,a,b)&&upright(&ps,&ring,t,b,a) {best=z;p=t;}
            }
            if best.is_finite() {cand.push((best,a,b,p,q));}
        }}
        cand.sort_by(|a,b|a.0.total_cmp(&b.0));
        let mut blocked=vec![false;ps.len()];let mut remap:Vec<_>=(0..ps.len()).collect();
        let mut count=0;let need=(fs.len()-512)/2;
        for (_,a,b,p,q) in cand {
            if blocked[a]||blocked[b] {continue;}
            ps[a]=p;qs[a]=q;remap[b]=a;count+=1;
            for &(v,_) in ring[a].iter().chain(&ring[b]) {blocked[v]=true;}
            if count==need {break;}
        }
        assert!(count>0);
        let want=fs.len()-2*count;
        fs=fs.into_iter().filter_map(|f|{
            let [a,b,c]=f.map(|v|remap[v]);(a!=b&&a!=c&&b!=c).then_some([a,b,c])
        }).collect();
        assert_eq!(fs.len(),want);
    }
    compact(&ps,fs)
}

fn metrics((ps,fs):&Mesh,scale:f64)->String {
    let o=ps[0];let mut v=0.;
    for &[a,b,c] in fs {v+=ps[a].sub(o).dot(ps[b].sub(o).cross(ps[c].sub(o)));}
    format!("{}:{}:{}",ps.len(),fs.len(),(v/6.*scale+0.5).floor() as i64)
}
fn main() {
    let mut s=1703019u32;
    let mut r=|| {s=s.wrapping_mul(1664525).wrapping_add(1013904223); (s>>8) as f64/8388608.-1.};
    let ps:Vec<_>=(0..20000).map(|_|P(r(),r(),r())).collect();let ico=sphere();
    let t0=Instant::now();let a=hull(&ps);let t1=Instant::now();let b=cubes();let t2=Instant::now();let c=qem(ico);let t3=Instant::now();
    println!("{} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),metrics(&a,1e6),metrics(&b,1e3),metrics(&c,10.));
}
