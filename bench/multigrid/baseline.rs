//! Standalone Rust implementation of the shared multigrid workloads.
use std::time::Instant;

fn dot(a: &[f64], b: &[f64]) -> f64 { a.iter().zip(b).map(|(&x, &y)| x*y).sum() }
fn signal(n: usize) -> Vec<f64> {
    (0..n).map(|i| (((i*173+(i%191)*33)%71) as i32-32) as f64*0.0625).collect()
}
fn checksum(x: &[f64]) -> u32 {
    let mut h = 2166136261u32;
    for &v in x {
        let q = (v*1e6+0.5f64.copysign(v)) as i32;
        for b in q.to_le_bytes() { h=(h^u32::from(b)).wrapping_mul(16777619); }
    }
    h
}
#[derive(Clone, Copy)]
struct Grid { n: usize, z: usize, m: usize, w: f64, d: f64 }
impl Grid {
    fn new(n: usize, z: usize) -> Self {
        let w=((n-1)*(n-1)) as f64;
        Self { n,z,m:n*n*z,w,d:w*if z==1 {4.0} else {6.0} }
    }
    fn edge(self,x:usize,y:usize,z:usize)->bool {
        x==0||y==0||x==self.n-1||y==self.n-1||(self.z>1&&(z==0||z==self.z-1))
    }
    fn xyz(self,i:usize)->(usize,usize,usize) { (i%self.n,(i/self.n)%self.n,i/(self.n*self.n)) }
    fn neighbors(self,x:&[f64],i:usize)->f64 {
        let (n,xy,w)=(self.n,self.n*self.n,self.w);
        let a=w*x[i-1]+w*x[i+1];let b=w*x[i-n]+w*x[i+n];
        (a+b)+if self.z==1 {0.0} else {w*x[i-xy]+w*x[i+xy]}
    }
    fn field(self,x:&[f64],b:Option<&[f64]>)->Vec<f64> {
        (0..self.m).map(|i| {
            let (a,y,z)=self.xyz(i);
            let ax=if self.edge(a,y,z) {x[i]} else {self.d*x[i]-self.neighbors(x,i)};
            b.map_or(ax,|r| r[i]-ax)
        }).collect()
    }
    fn smooth(self,b:&[f64],x:&mut [f64],first:usize) {
        for pass in 0..4 {for i in 0..self.m {
            let (a,y,z)=self.xyz(i);
            if !self.edge(a,y,z)&&((a+y+z)&1)==(first^(pass&1)) {x[i]=(b[i]+self.neighbors(x,i))/self.d;}
        }}
    }
    fn restrict(self,c:Grid,r:&[f64])->Vec<f64> {
        let mut b=vec![0.0;c.m];let n=c.n;
        let scale=if self.z==1 {0.25} else {0.125};
        for (i,&ri) in r.iter().enumerate() {
            let (x,y,z)=self.xyz(i);let v=ri*scale;
            let (wx,wy,wz)=((x&1) as f64*0.5,(y&1) as f64*0.5,(z&1) as f64*0.5);
            for dz in 0..2 {for dy in 0..2 {for dx in 0..2 {
                let (u,q,k)=(x/2+dx,y/2+dy,z/2+dz);
                let w=((v*[1.0-wz,wz][dz])*[1.0-wy,wy][dy])*[1.0-wx,wx][dx];
                if w!=0.0&&!c.edge(u,q,k) {b[u+n*(q+n*k)]+=w;}
            }}}
        }
        b
    }
    fn prolong(self,c:Grid,x:&mut [f64],e:&[f64]) {
        let n=c.n;
        for (i,xi) in x.iter_mut().enumerate() {
            let (a,y,z)=self.xyz(i);let j=a/2+n*(y/2+n*(z/2));
            let (xs,ys,zs)=(a&1,(y&1)*n,(z&1)*n*n);
            let (wx,wy,wz)=((a&1) as f64*0.5,(y&1) as f64*0.5,(z&1) as f64*0.5);
            let interp=|j:usize| (1.0-wy)*((1.0-wx)*e[j]+wx*e[j+xs])+wy*((1.0-wx)*e[j+ys]+wx*e[j+ys+xs]);
            *xi+=(1.0-wz)*interp(j)+wz*interp(j+zs);
        }
    }
    fn cycle(self,b:&[f64],x:&mut [f64]) {
        if self.n==3 {let i=self.m/2;x[i]=b[i]/self.d;return;}
        let c=Grid::new(1+self.n/2,if self.z==1 {1} else {1+self.z/2});
        self.smooth(b,x,0);
        let bc=self.restrict(c,&self.field(x,Some(b)));
        let mut e=vec![0.0;c.m];c.cycle(&bc,&mut e);
        self.prolong(c,x,&e);self.smooth(b,x,1);
    }
    fn solve(self,b:&[f64])->(Vec<f64>,usize) {
        let lift:Vec<_>=b.iter().enumerate().map(|(i,&v)| {
            let (x,y,z)=self.xyz(i);if self.edge(x,y,z) {v} else {0.0}
        }).collect();
        let rhs=self.field(&lift,Some(b));let den=dot(&rhs,&rhs).sqrt();
        let mut x=vec![0.0;self.m];
        for k in 0..=60 {
            let z:Vec<_>=x.iter().zip(&lift).map(|(a,b)| a+b).collect();
            let r=self.field(&z,Some(b));
            if dot(&r,&r).sqrt()/den<=1e-10 {return (z,k);}
            if k<60 {self.cycle(&rhs,&mut x);}
        }
        panic!("geometric convergence");
    }
}
struct Mat { n:usize,m:usize,p:Vec<usize>,j:Vec<usize>,v:Vec<f64> }
impl Mat {
    fn new(n:usize,m:usize,cap:usize)->Self {
        Self{n,m,p:vec![0;n+1],j:Vec::with_capacity(cap),v:Vec::with_capacity(cap)}
    }
    fn add(&mut self,j:usize,v:f64) {self.j.push(j);self.v.push(v);}
    fn finish(&mut self,i:usize) {self.p[i]=self.j.len();}
    fn row(&self,i:usize)->std::ops::Range<usize> {self.p[i]..self.p[i+1]}
    fn lookup(&self,i:usize,j:usize)->f64 {
        let off=self.p[i]; self.j[self.row(i)].binary_search(&j).map_or(0.0,|k|self.v[off+k])
    }
    fn transpose(&self)->Mat {
        let a=self;let mut t=Mat::new(a.m,a.n,a.j.len());
        t.j.resize(a.j.len(),0);t.v.resize(a.j.len(),0.0);
        for &j in &a.j {t.p[j+1]+=1;}
        for j in 0..a.m {t.p[j+1]+=t.p[j];}
        let mut at=t.p[..a.m].to_vec();
        for i in 0..a.n {for k in a.row(i) {
            let j=a.j[k];let q=at[j];at[j]+=1;t.j[q]=i;t.v[q]=a.v[k];
        }}
        t
    }
    fn product(&self,b:&Mat)->Mat {
        let a=self;let mut mark=vec![0;b.m];let mut cap=0;
        for i in 0..a.n {for k in a.row(i) {for q in b.row(a.j[k]) {
            let j=b.j[q];if mark[j]!=i+1 {mark[j]=i+1;cap+=1;}
        }}}
        let mut c=Mat::new(a.n,b.m,cap);mark.fill(0);
        let mut ids=Vec::with_capacity(b.m);let mut sum=vec![0.0;b.m];
        for i in 0..a.n {
            c.finish(i);ids.clear();
            for k in a.row(i) {for q in b.row(a.j[k]) {
                let j=b.j[q];let v=a.v[k]*b.v[q];
                if mark[j]==i+1 {sum[j]+=v;} else {mark[j]=i+1;sum[j]=v;ids.push(j);}
            }}
            ids.sort_unstable();for &j in &ids {if sum[j]!=0.0 {c.add(j,sum[j]);}}
        }
        c.finish(c.n);c
    }
    fn symmetrize(self)->Mat {
        let t=self.transpose();let mut u=Mat::new(self.n,self.m,2*self.j.len());
        for i in 0..self.n {
            u.finish(i);let (mut k,mut q)=(self.p[i],t.p[i]);
            while k<self.p[i+1]||q<t.p[i+1] {
                let mut j=if k<self.p[i+1]{self.j[k]}else{self.n};let h=if q<t.p[i+1]{t.j[q]}else{self.n};
                let v=if j<h {let v=0.5*self.v[k];k+=1;v}
                      else if h<j {j=h;let v=0.5*t.v[q];q+=1;v}
                      else {let v=0.5*self.v[k]+0.5*t.v[q];k+=1;q+=1;v};
                if v!=0.0 {u.add(j,v);}
            }
        }
        u.finish(u.n);u
    }
    fn apply(&self,x:&[f64])->Vec<f64> {
        (0..self.n).map(|i|self.row(i).map(|k|self.v[k]*x[self.j[k]]).sum()).collect()
    }
    fn residual(&self,x:&[f64],b:&[f64])->Vec<f64> {
        let mut r=self.apply(x);for (v,&bi) in r.iter_mut().zip(b){*v=bi-*v;}r
    }
}
fn jump(n:usize)->Mat {
    let mut a=Mat::new(n*n,n*n,5*n*n-4*n);let cross=1.0/(0.5+0.5/10000.0);
    for i in 0..a.n {
        let (x,y)=(i%n,i/n);let m=if x<n/2 {1.0} else {10000.0};
        let (g,h)=(if x==n/2 {cross} else {m},if x+1==n/2 {cross} else {m});
        a.finish(i);
        if y>0 {a.add(i-n,-m);}
        if x>0 {a.add(i-1,-g);}
        a.add(i,(g+h)+(m+m));
        if x+1<n {a.add(i+1,-h);}
        if y+1<n {a.add(i+n,-m);}
    }
    a.finish(a.n);a
}
fn strong(v:f64,cut:f64)->bool {if cut>0.0 {v<=-cut} else {cut<0.0&&v>=-cut}}
fn strengths(a:&Mat)->(Mat,Vec<f64>) {
    let mut s=Mat::new(a.n,a.n,a.j.len());let mut cut=vec![0.0;a.n];
    for (i,t) in cut.iter_mut().enumerate() {
        let (mut neg,mut pos)=(0.0f64,0.0f64);s.finish(i);
        for k in a.row(i) {if a.j[k]!=i {neg=neg.max(-a.v[k]);pos=pos.max(a.v[k]);}}
        *t=0.25*if neg>0.0 {neg} else {-pos};
        for k in a.row(i) {if a.j[k]!=i&&strong(a.v[k],*t){s.add(a.j[k],1.0);}}
    }
    s.finish(s.n);(s,cut)
}
fn common(s:&Mat,c:&[isize],i:usize,j:usize)->bool {
    let (mut k,mut q)=(s.p[i],s.p[j]);
    while k<s.p[i+1]&&q<s.p[j+1] {
        let (a,b)=(s.j[k],s.j[q]);
        if a<b {k+=1;} else if b<a {q+=1;} else {if c[a]>0{return true;}k+=1;q+=1;}
    }
    false
}
fn split(s:&Mat)->(Vec<isize>,usize) {
    let n=s.n;let st=s.transpose();let mut c=vec![0;n];
    let (mut head,mut next)=(vec![n;n],vec![n;n]);let mut high=0;
    for i in (0..n).rev() {let d=st.p[i+1]-st.p[i];next[i]=head[d];head[d]=i;high=high.max(d);}
    for d in (0..=high).rev() {
        let mut i=head[d];while i!=n {
            if c[i]==0 {c[i]=1;for k in st.row(i){let j=st.j[k];if c[j]==0 {c[j]=-1;}}}
            i=next[i];
        }
    }
    let snap=c.clone();
    for i in 0..n {if c[i]<0 {for k in s.row(i){let j=s.j[k];if c[j]<0&&!common(s,&snap,i,j){c[i]=1;break;}}}}
    let mut nc=0;for ci in &mut c {if *ci>0 {*ci=nc as isize;nc+=1;}}
    (c,nc)
}
fn interpolate(a:&Mat,d:&[f64],cut:&[f64],c:&[isize],nc:usize)->Mat {
    let mut p=Mat::new(a.n,nc,a.j.len());
    for i in 0..a.n {
        p.finish(i);if c[i]>=0 {p.add(c[i] as usize,1.0);continue;}
        let (mut neg,mut sel,mut pos)=(0.0,0.0,0.0);
        for k in a.row(i){let j=a.j[k];let v=a.v[k];if j!=i{
            if v<0.0 {neg+=v;if c[j]>=0&&strong(v,cut[i]){sel+=v;}}else{pos+=v;}
        }}
        let scale=if cut[i]<0.0 {1.0/d[i]}else{(neg/sel)/(d[i]+pos)};
        for k in a.row(i){let j=c[a.j[k]];if j>=0&&strong(a.v[k],cut[i]){p.add(j as usize,-a.v[k]*scale);}}
    }
    p.finish(p.n);p
}
struct Level { a:Mat,d:Vec<f64>,l:Vec<f64>,next:Option<(Mat,Mat,Box<Level>)> }
impl Level {
    fn new(a:Mat)->Self {
        let n=a.n;let d:Vec<_>=(0..n).map(|i|a.lookup(i,i)).collect();
        let mut l=Vec::new();let mut next=None;
        if n<=32 {
            l.resize(n*n,0.0);
            for i in 0..n {for j in 0..=i {
                let mut s=a.lookup(i,j);for k in 0..j {s-=l[i*n+k]*l[j*n+k];}
                l[i*n+j]=if i==j {s.sqrt()}else{s/l[j*n+j]};
            }}
        } else {
            let (s,cut)=strengths(&a);let (c,nc)=split(&s);
            if 4*nc<3*n {
                let p=interpolate(&a,&d,&cut,&c,nc);let pt=p.transpose();
                let ac=pt.product(&a.product(&p)).symmetrize();next=Some((p,pt,Box::new(Level::new(ac))));
            }
        }
        Self {a,d,l,next}
    }
    fn cycle(&self,b:&[f64])->Vec<f64> {
        let (a,n,l)=(&self.a,self.a.n,&self.l);let mut x=vec![0.0;n];
        if !l.is_empty() {
            let mut y=b.to_vec();
            for i in 0..n {let mut s=y[i];for j in 0..i {s-=l[i*n+j]*y[j];}y[i]=s/l[i*n+i];}
            for i in (0..n).rev(){let mut s=y[i];for j in i+1..n {s-=l[j*n+i]*x[j];}x[i]=s/l[i*n+i];}
            return x;
        }
        for pass in 0..4 {
            if let (2,Some((p,pt,c)))=(pass,&self.next) {
                let y=p.apply(&c.cycle(&pt.apply(&a.residual(&x,b))));
                for (v,yi) in x.iter_mut().zip(y){*v+=yi;}
            }
            for k in 0..n {
                let i=if pass<2 {k}else{n-1-k};let mut s=b[i];
                for q in a.row(i){let j=a.j[q];if j!=i{s-=a.v[q]*x[j];}}
                x[i]=s/self.d[i];
            }
        }
        x
    }
    fn pcg(&self,b:&[f64])->(Vec<f64>,usize) {
        let a=&self.a;let den=dot(b,b).sqrt();
        let mut x=vec![0.0;a.n];let mut r:Vec<_>=b.iter().map(|v|v/den).collect();
        let mut p=self.cycle(&r);let mut rho=dot(&r,&p);
        for k in 1..=60 {
            let q=a.apply(&p);let alpha=rho/dot(&p,&q);
            for (xi,&pi) in x.iter_mut().zip(&p){*xi+=alpha*pi;}
            let solution:Vec<_>=x.iter().map(|v|v*den).collect();
            let rt=a.residual(&solution,b);if dot(&rt,&rt).sqrt()/den<=1e-10{return(solution,k);}
            for (ri,qi) in r.iter_mut().zip(q){*ri-=alpha*qi;}
            let restart=dot(&r,&r).sqrt()<=1e-10;if restart{r=rt.into_iter().map(|v|v/den).collect();}
            let z=self.cycle(&r);let rho1=dot(&r,&z);let beta=rho1/rho;rho=rho1;
            for (pi,zi) in p.iter_mut().zip(z){*pi=if restart {zi}else{zi+beta**pi};}
        }
        panic!("algebraic convergence");
    }
}
fn main() {
    let key=std::env::args().nth(1).expect("workload");
    let begin:Instant;
    let (x,k)=match key.as_str() {
        "amg2"=>{let a=jump(128);let b=a.apply(&signal(a.n));begin=Instant::now();Level::new(a).pcg(&b)},
        "gmg2"|"gmg3"=>{let g=if key=="gmg2"{Grid::new(257,1)}else{Grid::new(33,33)};let b=g.field(&signal(g.m),None);begin=Instant::now();g.solve(&b)},
        _=>panic!("unknown workload"),
    };
    let elapsed=begin.elapsed().as_nanos();
    println!("CHECK {k} {} {elapsed}",checksum(&x));
}
