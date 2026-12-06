// P1 reference in safe Rust. The structured grid gives the CSR row pattern directly.
use std::time::Instant;

struct Grid {
    nx: usize, ny: usize, d: usize, hx: f64, hy: f64,
    p: Vec<usize>, col: Vec<usize>, a: Vec<f64>, b: Vec<f64>, fixed: Vec<bool>,
}
impl Grid {
    fn new(nx: usize, ny: usize, d: usize, hx: f64, hy: f64) -> Self {
        let n = (nx+1)*(ny+1)*d;
        let mut p = vec![0];
        let mut fixed = Vec::with_capacity(n);
        let mut col = Vec::with_capacity(n*7*d);
        for y in 0..=ny { for x in 0..=nx { for _ in 0..d {
            for (dx,dy) in [(-1,-1),(0,-1),(-1,0),(0,0),(1,0),(0,1),(1,1)] {
                let a=x as isize+dx; let b=y as isize+dy;
                if a>=0 && b>=0 && (a as usize)<=nx && (b as usize)<=ny {
                    let first=(b as usize*(nx+1)+a as usize)*d;
                    col.extend(first..first+d);
                }
            }
            p.push(col.len());
            fixed.push(x==0 || (d==1 && (y==0 || x==nx || y==ny)));
        }}}
        let nnz=col.len();
        Self { nx,ny,d,hx,hy,p,col,a:vec![0.;nnz],b:vec![0.;nnz],fixed }
    }
    fn tri(&self, x: usize, y: usize, h: bool) -> ([usize;3], [f64;3], [f64;3]) {
        let w=self.nx+1; let p=y*w+x;
        let ix=1./self.hx; let iy=1./self.hy;
        if h { ([p,p+w+1,p+w],[0.,ix,-ix],[-iy,0.,iy]) }
        else { ([p,p+1,p+w+1],[-ix,ix,0.],[0.,-iy,iy]) }
    }
    fn assemble(&mut self, heat: bool) -> Vec<f64> {
        let mut rhs=vec![0.;self.fixed.len()];
        let area=self.hx*self.hy/2.; let d11=1000./(1.-0.3*0.3); let d12=0.3*d11; let mu=500./1.3;
        for y in 0..self.ny { for x in 0..self.nx { for h in [false,true] {
            let (v,dx,dy)=self.tri(x,y,h);
            for i in 0..3*self.d {
                let (u,a)=(i/self.d,i%self.d); let row=v[u]*self.d+a;
                if !heat && self.d==1 { rhs[row]+=area/3.; }
                for j in 0..3*self.d {
                    let (z,b)=(j/self.d,j%self.d); let col=v[z]*self.d+b;
                    let k=(self.p[row]..self.p[row+1]).find(|&p| self.col[p]==col).unwrap();
                    let stiff=area*if self.d==1 { dx[u]*dx[z]+dy[u]*dy[z] } else {
                        let (p,s)=if a==0 { (dx[u],dy[u]) } else { (dy[u],dx[u]) };
                        let (q,t)=if b==0 { (dx[z],dy[z]) } else { (dy[z],dx[z]) };
                        (if a==b { d11 } else { d12 })*p*q+mu*s*t
                    };
                    let mass=area*if i==j { 1./6. } else { 1./12. };
                    self.a[k]+=if heat { mass+0.0005*stiff } else { stiff };
                    if heat { self.b[k]+=mass-0.0005*stiff; }
                }
            }
        }}}
        if self.d==2 { for y in 0..self.ny {
            let j=2*(y*(self.nx+1)+self.nx)+1;
            for (s,w) in [(0.11270166537925831,5./18.),(0.5,4./9.),(0.88729833462074169,5./18.)] {
                let p=-0.5+(y as f64+s)*self.hy;
                let f=-6.*(0.25-p*p)*w*self.hy;
                rhs[j]+=(1.-s)*f; rhs[j+2*(self.nx+1)]+=s*f;
            }
        }}
        for (i,ri) in rhs.iter_mut().enumerate() {
            if self.fixed[i] { *ri=0.; }
            for k in self.p[i]..self.p[i+1] { let j=self.col[k];
                if self.fixed[i] || self.fixed[j] { self.a[k]=if i==j { 1. } else { 0. }; }
            }
        }
        rhs
    }
    fn mul(&self, a: &[f64], x: &[f64], y: &mut [f64]) {
        for (i,yi) in y.iter_mut().enumerate() {
            *yi=(self.p[i]..self.p[i+1]).map(|k| a[k]*x[self.col[k]]).sum();
        }
    }
    fn recover(&self, u: &[f64]) -> Vec<f64> {
        let d11=1000./(1.-0.3*0.3); let d12=0.3*d11; let mu=500./1.3;
        let mut s=Vec::with_capacity(self.nx*self.ny*8);
        for y in 0..self.ny { for x in 0..self.nx { for h in [false,true] {
            let (v,dx,dy)=self.tri(x,y,h);
            let (mut ex,mut ey,mut t)=(0.,0.,0.);
            for i in 0..3 { ex+=dx[i]*u[2*v[i]]; ey+=dy[i]*u[2*v[i]+1];
                t+=dy[i]*u[2*v[i]]+dx[i]*u[2*v[i]+1]; }
            let (xx,yy,xy)=(d11*ex+d12*ey,d12*ex+d11*ey,mu*t);
            s.extend([xx,yy,xy,(xx*xx-xx*yy+yy*yy+3.*xy*xy).sqrt()]);
        }}}
        s
    }
}

fn dot(x: &[f64], y: &[f64]) -> f64 { x.iter().zip(y).map(|(a,b)| a*b).sum() }

fn pcg(g: &Grid, b: &[f64], x: &mut [f64]) -> f64 {
    let n=x.len(); let mut q=vec![0.;n]; g.mul(&g.a,x,&mut q);
    let mut r: Vec<_>=b.iter().zip(&q).map(|(a,b)| a-b).collect();
    let d: Vec<_>=(0..n).map(|i| 1./g.a[(g.p[i]..g.p[i+1]).find(|&k| g.col[k]==i).unwrap()]).collect();
    let mut p: Vec<_>=d.iter().zip(&r).map(|(a,b)| a*b).collect();
    let mut rho=dot(&r,&p); let mut r2=dot(&r,&r); let b2=dot(b,b); let mut it=0;
    while r2>1e-20*b2 {
        assert!(it<20000); it+=1;
        g.mul(&g.a,&p,&mut q); let alpha=rho/dot(&p,&q);
        let mut next=0.; r2=0.;
        for i in 0..n { x[i]+=alpha*p[i]; r[i]-=alpha*q[i]; r2+=r[i]*r[i]; next+=d[i]*r[i]*r[i]; }
        let beta=next/rho; rho=next;
        for i in 0..n { p[i]=d[i]*r[i]+beta*p[i]; }
    }
    g.mul(&g.a,x,&mut q);
    r2=b.iter().zip(&q).map(|(a,b)| (a-b)*(a-b)).sum();
    assert!(r2<=(if g.d==2 { 1e-16 } else { 1.21e-20 })*b2); r2.sqrt()
}

fn solve(name: &str) -> (Vec<f64>,Vec<f64>,f64) {
    let heat=name=="heat"; let elastic=name=="elastic";
    let (nx,ny,d,l)=match name { "poisson"=>(120,120,1,1.), "heat"=>(60,60,1,1.), "elastic"=>(80,20,2,8.), _=>panic!("invalid workload") };
    let mut g=Grid::new(nx,ny,d,l/nx as f64,1./ny as f64);
    let mut rhs=g.assemble(heat); let mut u=vec![0.;rhs.len()];
    let mut res=0.;
    if heat {
        for (i,ui) in u.iter_mut().enumerate() {
            let x=(i%(nx+1)) as f64*g.hx; let y=(i/(nx+1)) as f64*g.hy; *ui=x*(1.-x)*y*(1.-y);
        }
        for _ in 0..50 {
            g.mul(&g.b,&u,&mut rhs);
            for (i,r) in rhs.iter_mut().enumerate() { if g.fixed[i] { *r=0.; } }
            res=pcg(&g,&rhs,&mut u);
        }
    } else { res=pcg(&g,&rhs,&mut u); }
    let stress=if elastic { g.recover(&u) } else { vec![] };
    (u,stress,res)
}

fn checksum(v: &[f64]) -> String {
    let (mut a,mut b,mut c)=(0.,0.,0.);
    for (i,&x) in v.iter().enumerate() { a+=x; b+=x*(i%101+1) as f64; c+=x*x; }
    let k=1e5/v.len().max(1) as f64;
    format!("{}:{}:{}",(a*k).round() as i64,(b*k).round() as i64,(c*k).round() as i64)
}

fn main() {
    let name=std::env::args().nth(1).expect("workload");
    std::hint::black_box(solve(&name));
    let t=Instant::now(); let (x,s,r)=solve(&name); let ms=t.elapsed().as_secs_f64()*1000.;
    println!("{ms:.6} {}:{} {r:.17e}",checksum(&x),checksum(&s));
}
