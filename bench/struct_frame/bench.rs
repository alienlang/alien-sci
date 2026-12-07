//! Rust reference arm. All numerical arrays are native f64; no C/BLAS is linked.
use std::{env, time::Instant};

#[derive(Clone, Copy)]
struct Edge(usize, usize, usize);
struct Model { n: usize, fixed: usize, edges: Vec<Edge> }
const AXIS: [[usize;3];3] = [[0,1,2],[1,0,2],[2,1,0]];
const SIGN: [[f64;3];3] = [[1.,1.,1.],[1.,-1.,1.],[1.,1.,-1.]];
const BEND: [[usize;4];2] = [[1,5,7,11],[2,4,8,10]];
const EK:[f64;16] = [12.,6.,-12.,6.,6.,4.,-6.,2.,-12.,-6.,12.,-6.,6.,2.,-6.,4.];
const MT:[f64;16] = [156.,22.,54.,-13.,22.,4.,13.,-3.,54.,13.,156.,-22.,-13.,-3.,-22.,4.];
const MR:[f64;16] = [36.,3.,-36.,3.,3.,4.,-3.,-1.,-36.,-3.,36.,-3.,3.,-1.,-3.,4.];
const Q:[f64;12] = [0.,-1./128.,1./256.,0.,-1./1536.,-1./768.,0.,-1./128.,1./256.,0.,1./1536.,1./768.];

fn fixture(build: bool) -> Model {
    let mut edges = Vec::with_capacity(if build {144} else {20});
    if build {
        for i in 0..64 { for j in 0..3 { if (i>>(2*j))&3 != 3 {edges.push(Edge(i,i+(1<<(2*j)),j));} } }
    } else { for i in 0..20 {edges.push(Edge(i,i+1,i%3));} }
    Model {n:if build{384}else{126}, fixed:if build{96}else{6}, edges}
}
fn pair(v:&mut [f64],d:usize,a:f64,b:f64) {
    v[d*13]=a;v[(d+6)*13]=a;v[d*13+6]=b;v[d*13+72]=b;
}
fn local(v:&mut [f64],mass:bool) {
    if mass {pair(v,0,1.875/3.,1.875/6.);pair(v,3,0.3125/3.,0.3125/6.)}
    else {pair(v,0,12.,-12.);pair(v,3,0.525,-0.525)}
    for p in 0..2 {for i in 0..4 {for j in 0..4 {
        let k=i*4+j;
        let x=if mass {1.875*MT[k]/420.+[0.1875,0.125][p]*MR[k]/30.} else {[1.2,0.8][p]*EK[k]};
        v[12*BEND[p][i]+BEND[p][j]]=if p==1&&(i^j)&1!=0 {-x}else{x};
    }}}
}
fn global(Edge(a,b,k):Edge,i:usize)->usize {6*(if i<6{a}else{b})+3*((i%6)/3)+AXIS[k][i%3]}
fn assemble(m:&Model,mass:bool,mut load:Option<&mut [f64]>) -> Vec<f64> {
    let n=m.n;
    let mut k=vec![0.;n*n];let mut z=[0.;144];
    for &e in &m.edges {
        local(&mut z,mass);
        for i in 0..12 {
            let r=global(e,i);let s=SIGN[e.2][i%3];
            if let Some(f)=&mut load {f[r]+=s*Q[i];}
            for j in 0..12 {k[r*n+global(e,j)]+=s*SIGN[e.2][j%3]*z[12*i+j];}
        }
    }
    k
}
fn sub(a:&[f64],m:&Model)->Vec<f64> {
    let n=m.n-m.fixed;
    let mut b=vec![0.;n*n];
    for i in 0..n {let p=(i+m.fixed)*m.n+m.fixed;b[i*n..(i+1)*n].copy_from_slice(&a[p..p+n]);}
    b
}
// Four independent lanes, fused in optimized native code where supported.
fn dot4(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len();
    let b = &b[..n];
    let (mut s0, mut s1, mut s2, mut s3) = (0., 0., 0., 0.);
    let end = n & !3;
    for i in (0..end).step_by(4) {
        s0 = a[i].mul_add(b[i], s0);
        s1 = a[i+1].mul_add(b[i+1], s1);
        s2 = a[i+2].mul_add(b[i+2], s2);
        s3 = a[i+3].mul_add(b[i+3], s3);
    }
    let mut s = (s0+s1)+(s2+s3);
    for i in end..n { s+=a[i]*b[i]; }
    s
}
fn transpose(a: &[f64],n: usize) -> Vec<f64> {
    let mut t=vec![0.;n*n];
    for i in 0..n { for j in 0..n { t[j*n+i]=a[i*n+j]; } }
    t
}
fn chol(a:&[f64],n:usize)->Vec<f64> {
    let mut l=vec![0.;n*n];
    for i in 0..n {for j in 0..=i {
        let x=a[i*n+j]-dot4(&l[i*n..i*n+j],&l[j*n..j*n+j]);
        if i==j {assert!(x>1e-14*a[i*n+i]);l[i*n+j]=x.sqrt();} else {l[i*n+j]=x/l[j*n+j];}
    }}
    l
}
fn forward(l: &[f64], b: &[f64], x: &mut [f64], n: usize) {
    for i in 0..n { x[i]=(b[i]-dot4(&l[i*n..i*n+i],&x[..i]))/l[i*n+i]; }
}
fn backward(lt: &[f64], x: &mut [f64], n: usize) {
    for i in (0..n).rev() { x[i]=(x[i]-dot4(&lt[i*n+i+1..(i+1)*n],&x[i+1..n]))/lt[i*n+i]; }
}
fn solve(l: &[f64], lt: &[f64], b: &[f64], x: &mut [f64], n: usize) {
    forward(l,b,x,n);
    backward(lt,x,n);
}
fn stat(m:&Model)->Vec<f64> {
    let (n,fix)=(m.n,m.fixed);
    let mut f=vec![0.;n];let mut out=vec![0.;2496];
    for i in fix..n {f[i]=((i%11) as f64-5.)/128.;}
    let k=assemble(m,false,Some(&mut f));
    let l=chol(&sub(&k,m),n-fix);
    solve(&l,&transpose(&l,n-fix),&f[fix..],&mut out[fix..n],n-fix);
    for i in 0..fix {out[n+i]=dot4(&k[i*n..(i+1)*n],&out[..n])-f[i];}
    let mut z=[0.;144];let mut u=[0.;12];
    for (ix,&e) in m.edges.iter().enumerate() {
        local(&mut z,false);
        for i in 0..12 {u[i]=SIGN[e.2][i%3]*out[global(e,i)];}
        for i in 0..12 {out[2*n+ix*12+i]=dot4(&z[12*i..12*(i+1)],&u)-Q[i];}
    }
    out
}
// Writes both triangular sweeps along contiguous rows.
fn reduce(l:&[f64],a:&[f64],n:usize)->Vec<f64> {
    let mut x=vec![0.;n*n];let mut z=vec![0.;n*n];
    for i in 0..n {forward(l,&a[i*n..(i+1)*n],&mut x[i*n..(i+1)*n],n);}
    let xt=transpose(&x,n);
    for i in 0..n {forward(l,&xt[i*n..(i+1)*n],&mut z[i*n..(i+1)*n],n);}
    for i in 0..n {for j in 0..i {let v=0.5*(z[i*n+j]+z[j*n+i]);z[i*n+j]=v;z[j*n+i]=v;}}
    z
}
fn house(a:&mut [f64],q:&mut [f64],d:&mut [f64],e:&mut [f64],n:usize) {
    let mut w=vec![0.;n];let mut p=vec![0.;n];
    for i in 0..n {q[i*n+i]=1.;}
    for k in 0..n-2 {
        let h=k+1;
        for i in h..n {w[i]=a[i*n+k];}
        let norm=dot4(&w[h..],&w[h..]).sqrt();if norm==0. {continue}
        e[k] = -norm.copysign(w[h]);w[h]-=e[k];
        let wn=dot4(&w[h..],&w[h..]).sqrt();
        for x in &mut w[h..] {*x/=wn;}
        for i in h..n {p[i]=dot4(&a[i*n+h..(i+1)*n],&w[h..]);}
        let wp=dot4(&w[h..],&p[h..]);
        for i in h..n {p[i]-=wp*w[i];}
        for i in h..n {for j in h..=i {let v=a[i*n+j]-2.*(w[i]*p[j]+p[i]*w[j]);a[i*n+j]=v;a[j*n+i]=v;}}
        for i in 0..n {let s=2.*dot4(&q[i*n+h..(i+1)*n],&w[h..]);for j in h..n {q[i*n+j]-=s*w[j];}}
    }
    e[n-2]=a[(n-1)*n+n-2];for i in 0..n {d[i]=a[i*n+i];}
}
fn ql(q:&mut [f64],d:&mut [f64],e:&mut [f64],n:usize) {
    for l in 0..n {for it in 0.. {
        let mut m=l;
        while m+1<n&&e[m].abs()>f64::EPSILON*(d[m].abs()+d[m+1].abs()) {m+=1;}
        if m==l {break}
        assert!(it<80,"QL did not converge");
        let mut g=(d[l+1]-d[l])/(2.*e[l]);let mut r=(g*g+1.).sqrt();
        g=d[m]-d[l]+e[l]/(g+r.copysign(g));
        let (mut s,mut c,mut p,mut done)=(1.,1.,0.,false);
        for i in (l..m).rev() {
            let (f,b)=(s*e[i],c*e[i]);r=(f*f+g*g).sqrt();e[i+1]=r;
            if r==0. {d[i+1]-=p;e[m]=0.;done=true;break}
            s=f/r;c=g/r;g=d[i+1]-p;r=(d[i]-g)*s+2.*c*b;
            p=s*r;d[i+1]=g+p;g=c*r-b;
            for j in 0..n {let (u,v)=(q[j*n+i],q[j*n+i+1]);q[j*n+i+1]=s*u+c*v;q[j*n+i]=c*u-s*v;}
        }
        if !done {d[l]-=p;e[l]=g;e[m]=0.;}
    }}
}
fn inertia(m:&[f64],n:usize)->Vec<f64> {
    m.chunks_exact(n).map(|row|row.iter().step_by(6).sum()).collect()
}
fn operators(m:&Model)->(Vec<f64>,Vec<f64>) {(sub(&assemble(m,false,None),m),sub(&assemble(m,true,None),m))}
fn modal(m:&Model)->Vec<f64> {
    let n=m.n-m.fixed;
    let (k,mass)=operators(m);
    drop(chol(&k,n)); // Match the elastic-mechanism preflight.
    let l=chol(&mass,n);
    let mut a=reduce(&l,&k,n);let mut q=vec![0.;n*n];let mut d=vec![0.;n];let mut e=vec![0.;n];
    house(&mut a,&mut q,&mut d,&mut e,n);ql(&mut q,&mut d,&mut e,n);
    let mr=inertia(&mass,n);let den=mr.iter().step_by(6).sum::<f64>();
    let mut order:Vec<_>=(0..n).collect();order.sort_unstable_by(|&i,&j|d[i].total_cmp(&d[j]));
    let lt=transpose(&l,n);let mut qt=transpose(&q,n);
    let mut out=vec![0.;2*n];
    for (j,p) in order.into_iter().enumerate() {
        let mode=&mut qt[p*n..(p+1)*n];
        backward(&lt,mode,n);
        let s=dot4(&mr,mode);
        out[j]=d[p].sqrt();out[n+j]=s*s/den;
    }
    out
}
fn inputs(m:&Model)->(Vec<f64>,Vec<f64>,Vec<f64>) {
    let n=m.n-m.fixed;let (k,mass)=operators(m);let r=inertia(&mass,n);
    let mut f=vec![0.;501*n];
    for i in 0..=500 {for j in 0..n {f[i*n+j]=(((i*17%41) as f64-20.)/2048.)*r[j];}}
    (k,mass,f)
}
fn dynamic(k:&[f64],m:&[f64],f:&[f64])->Vec<f64> {
    const N:usize=120;const SIZE:usize=501*N;const DT:f64=0.01;
    let bu=0.25*DT*DT;let bv=0.5*DT;
    let c:Vec<_>=m.iter().zip(k).map(|(&x,&y)|0.015*x+0.0002*y).collect();
    let eff:Vec<_>=(0..N*N).map(|i|m[i]+(bv*c[i]+bu*k[i])).collect();
    let l0=chol(m,N);let l=chol(&eff,N);let mut out=vec![0.;3*SIZE];
    let (u,t)=out.split_at_mut(SIZE);let (v,a)=t.split_at_mut(SIZE);
    let (mut up,mut vp,mut b)=([0.;N],[0.;N],[0.;N]);
    let lt0=transpose(&l0,N);let lt=transpose(&l,N);
    solve(&l0,&lt0,f,a,N);
    for i in 1..=500 {
        let q=i*N;let p=q-N;
        for j in 0..N {up[j]=(u[p+j]+DT*v[p+j])+bu*a[p+j];vp[j]=v[p+j]+bv*a[p+j];}
        for j in 0..N {b[j]=(f[q+j]-dot4(&k[j*N..(j+1)*N],&up))-dot4(&c[j*N..(j+1)*N],&vp);}
        solve(&l,&lt,&b,&mut a[q..q+N],N);
        for j in 0..N {u[q+j]=up[j]+bu*a[q+j];v[q+j]=vp[j]+bv*a[q+j];}
    }
    out
}
fn digest(x:&[f64],scale:f64)->u32 {
    x.iter().fold(2166136261u32,|h,&x|{
        let v=(x*scale+0.5).floor();assert!(v.abs()<=2147483647.);
        (h^(v as i32 as u32)).wrapping_mul(16777619)
    })
}
fn main() {
    let mode=env::args().nth(1).expect("workload required");
    let m=fixture(mode=="static");
    let (work,scale):(Box<dyn Fn()->Vec<f64>>,f64)=match mode.as_str() {
        "static"=>(Box::new(||stat(&m)),1048576.),"modal"=>(Box::new(||modal(&m)),65536.),
        "dynamic"=>{let (k,mass,f)=inputs(&m);(Box::new(move||dynamic(&k,&mass,&f)),262144.)},
        _=>panic!("unknown workload"),
    };
    std::hint::black_box(work());
    let t=Instant::now();let out=work();let ns=t.elapsed().as_nanos();
    println!("CHECK {} {} {}",digest(&out,scale),out.len(),ns);
}
