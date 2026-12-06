// Independent Rust reference: fixed-size UKF, packed particles and matrix-free graph PCG.
use std::f64::consts::PI;

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

const SPREAD: f64 = 0.7 * 0.7 * 6.0;
const OFF: f64 = 0.5 / SPREAD;
const MID: f64 = 1.0 - 6.0 / SPREAD + (1.0 - 0.7 * 0.7 + 2.0);
type State = [f64; 6];
type Cov = [[f64; 6]; 6];
type Sigma = [[f64; 6]; 13];

fn motion([x, y, u, v, a, b]: State) -> State {
    [x+(0.1*u+0.005*a),y+(0.1*v+0.005*b),0.99*u+0.1*a,0.99*v+0.1*b,
     0.98*a+0.002*(0.1*y).sin(),0.98*b-0.002*(0.1*x).sin()]
}
fn observe(x: State) -> State {
    [x[0]+0.03*(x[1]*x[1]),x[1]+0.015*x[0].sin(),0.,0.,0.,0.]
}
fn points(x: State, p: &Cov) -> Sigma {
    let mut l = [[0.; 6]; 6];
    for i in 0..6 { for j in 0..=i {
        let v=p[i][j]-dot(&l[i][..j], &l[j][..j]);
        l[i][j] = if i==j {v.sqrt()} else {v/l[j][j]};
    }}
    let mut a=[x;13];
    for j in 0..6 {for i in 0..6 {
        a[1+2*j][i]+=SPREAD.sqrt()*l[i][j];a[2+2*j][i]-=SPREAD.sqrt()*l[i][j];
    }}
    a
}
fn moments(a: &Sigma,d:usize,noise:f64) -> (State,Cov) {
    let mut u=[0.;6]; let mut p=[[0.;6];6];
    for i in 0..d {
        for k in (1..13).step_by(2) {u[i]+=OFF*((a[k][i]-a[0][i])+(a[k+1][i]-a[0][i]));}
        u[i]+=a[0][i];
    }
    for i in 0..d {for j in 0..d {
        let mut v=MID*((a[0][i]-u[i])*(a[0][j]-u[j]));
        for pt in &a[1..] {v+=OFF*((pt[i]-u[i])*(pt[j]-u[j]));}
        p[i][j]=v+if i==j {noise} else {0.};
    }}
    (u,p)
}
fn ukf() -> Vec<f64> {
    let mut x=[0.1,-0.1,0.7,0.5,0.,0.]; let mut t=[0.2,-0.3,0.8,0.6,0.04,-0.03]; let mut p=[[0.;6];6];
    for (i,row) in p.iter_mut().enumerate() {row[i]=0.08;}
    for i in 0..500 {
        t=motion(t);let mut z=observe(t); z[0]+=0.03*(0.17*i as f64).sin();z[1]+=0.025*(0.17*i as f64).cos();
        (x,p)=moments(&points(x,&p).map(motion),6,0.0004);
        let a=points(x,&p);let b=a.map(observe);let (u,v)=moments(&b,2,0.0064);
        let det=v[0][0]*v[1][1]-v[0][1]*v[1][0];let mut k=[[0.;2];6];let mut c=[[0.;2];6];
        for i in 0..6 {
            for j in 0..2 {for h in 1..13 {c[i][j]+=OFF*((a[h][i]-x[i])*(b[h][j]-u[j]));}}
            k[i]=[(c[i][0]*v[1][1]-c[i][1]*v[0][1])/det,(c[i][1]*v[0][0]-c[i][0]*v[1][0])/det];
            x[i]+=k[i][0]*(z[0]-u[0])+k[i][1]*(z[1]-u[1]);
        }
        for i in 0..6 {for j in 0..6 {p[i][j]-=dot(&k[i],&c[j]);}}
    }
    x.into_iter().chain((0..6).map(|i|p[i][i])).collect()
}

fn range(x:f64,y:f64,a:f64,b:f64)->f64 {let u=x-a;let v=y-b;(u*u+v*v).sqrt()}
fn pf() -> Vec<f64> {
    const N:usize=2000;
    let mut x=[[0.;2];N];let mut y=x;let mut w=[0.;N];let mut seed=8391u32;
    let mut rand=|| {seed=seed.wrapping_mul(1664525).wrapping_add(1013904223); f64::from(seed)/4294967296.};
    for (j,v) in x.iter_mut().enumerate() {*v=[0.01*((j%50) as f64-25.),0.01*((j/50) as f64-20.)];}
    for step in 1..=200 {
        let t=step as f64;let a=0.036*t;let b=-0.021*t;
        let z1=range(a,b,-1.,-2.)+0.025*(t*0.13).sin();let z2=range(a,b,9.,2.)+0.025*(t*0.17).cos();
        let mut max=f64::NEG_INFINITY;
        for j in 0..N {
            let u=rand()-0.5;x[j][0]+=0.036+0.08*u;x[j][1]+=-0.021+0.06*(7.*u).sin();
            let d1=range(x[j][0],x[j][1],-1.,-2.)-z1;let d2=range(x[j][0],x[j][1],9.,2.)-z2;
            w[j]=-50.*(d1*d1+d2*d2);max=max.max(w[j]);
        }
        let mut sum=0.;for w in &mut w {*w=(*w-max).exp();sum+=*w;}
        if step<200 {
            let u=rand();let mut k=0;let mut c=w[0];
            for (j,out) in y.iter_mut().enumerate() {while k<N-1 && (j as f64+u)/N as f64*sum>=c {k+=1;c+=w[k];}*out=x[k];}
            std::mem::swap(&mut x,&mut y);
        } else {
            let mut mu=[0.;2];let mut c=[[0.;2];2];let mut q=0.;
            for j in 0..N {w[j]/=sum;mu[0]+=w[j]*x[j][0];mu[1]+=w[j]*x[j][1];q+=w[j]*w[j];}
            for j in 0..N {for a in 0..2 {for b in 0..2 {c[a][b]+=w[j]*((x[j][a]-mu[a])*(x[j][b]-mu[b]));}}}
            return vec![mu[0],mu[1],c[0][0],c[0][1],c[1][0],c[1][1],1./q];
        }
    }
    unreachable!()
}

const N:usize=256;
const E:usize=400;
const D:usize=3*N;
type Pose=[f64;3];
struct Edge {ids:[usize;6],z:Pose,h:[[f64;6];6]}
fn wrap(mut x:f64)->f64 {if x>PI {x-=2.*PI;} if x<=-PI {x+=2.*PI;} x}
fn relative(a:&[f64],b:&[f64])->Pose {
    let (x,y)=(b[0]-a[0],b[1]-a[1]);let (s,c)=a[2].sin_cos();[c*x+s*y,c*y-s*x,wrap(b[2]-a[2])]
}
fn perturb(p: Pose,i:usize,n:f64)->Pose {
    let v=i as f64;[p[0]+n*(0.73*v).sin(),p[1]+n*(1.13*v).cos(),wrap(p[2]+0.4*n*(0.29*v).sin())]
}
fn linearize(x:&[f64],e:&mut Edge,out:Option<(&mut[f64],&mut[f64])>)->f64 {
    let (p,q,z)=(&x[e.ids[0]..],&x[e.ids[3]..],e.z);let u=relative(p,q);let (sz,cz)=z[2].sin_cos();
    let (v,w)=(u[0]-z[0],u[1]-z[1]);let (a,b)=(cz*v+sz*w,cz*w-sz*v);
    let d=wrap(u[2]-z[2]);let h=0.5*d;let t=d*d;
    let (c,dc)=if d.abs()<0.01 {(1.-t*(1./12.+t*(1./720.+t/30240.)),-d*(1./6.+t*(1./180.+t/5040.)))}
                   else {let (s,co)=h.sin_cos();let ct=co/s;(h*ct,0.5*(ct-h/(s*s)))};
    let r=[c*a+h*b,c*b-h*a,d];let weights=[4.,4.,16.];
    if let Some((rhs,diag))=out {
        let (sp,cp)=(p[2]+z[2]).sin_cos();let (g,j,k,l)=(c*cp-h*sp,c*sp+h*cp,dc*a+0.5*b,dc*b-0.5*a);
        let (tx,ty)=(cz*u[1]-sz*u[0],-cz*u[0]-sz*u[1]);
        let jac=[[-g,-j,c*tx+h*ty-k,g,j,k],[j,-g,c*ty-h*tx-l,-j,g,l],[0.,0.,-1.,0.,0.,1.]];
        for (i,&ii) in e.ids.iter().enumerate() {if ii>=3 {
            for s in 0..3 {rhs[ii]-=weights[s]*jac[s][i]*r[s];diag[ii]+=weights[s]*jac[s][i]*jac[s][i];}
            for (j,&jj) in e.ids.iter().enumerate() {if jj>=3 {
                e.h[i][j]=(0..3).map(|s|weights[s]*jac[s][i]*jac[s][j]).sum();
            }}
        }}
    }
    4.*(r[0]*r[0]+r[1]*r[1])+16.*r[2]*r[2]
}
fn objective(x:&[f64],es:&mut[Edge])->f64 {es.iter_mut().map(|e|linearize(x,e,None)).sum()}
fn solve(es:&[Edge],b:[f64;D],d:[f64;D],l:f64)->[f64;D] {
    let mut x=[0.;D]; let mut r=b; let mut p=x; let mut q=x; let mut z=x;
    for i in 3..D {p[i]=r[i]/((1.+l)*d[i]);}
    let mut rz=dot(&r,&p);let tol=1e-24*dot(&b,&b);
    for _ in 0..2048 {
        if rz<=0. {break;}
        for i in 0..D {q[i]=l*d[i]*p[i];}
        for e in es {for (i,&ii) in e.ids.iter().enumerate() {if ii>=3 {
            let v:f64=e.ids.iter().enumerate().map(|(j,&jj)|e.h[i][j]*p[jj]).sum(); q[ii]+=v;
        }}}
        let a=rz/dot(&p,&q);for i in 3..D {x[i]+=a*p[i];r[i]-=a*q[i];}
        if dot(&r,&r)<=tol {break;}
        for i in 3..D {z[i]=r[i]/((1.+l)*d[i]);}
        let nr=dot(&r,&z);let beta=nr/rz;rz=nr;
        for i in 3..D {p[i]=z[i]+beta*p[i];}
    }
    x
}
fn graph()->Vec<f64> {
    let mut truth=[[0.;3];N];let mut x=[0.;D];let mut l=1e-5;
    for (i,t) in truth.iter_mut().enumerate() {
        let a=2.*PI*(i as f64/N as f64); *t=[6.*a.cos(),6.*a.sin(),wrap(a+PI/2.)];
        x[3*i..3*i+3].copy_from_slice(&if i==0 {*t} else {perturb(*t,i,0.55)});
    }
    let mut es:Vec<_>=(0..E).map(|i| {
        let a=i%N;let b=(a+if i<N {1} else {N/4})%N;
        Edge{ids:[3*a,3*a+1,3*a+2,3*b,3*b+1,3*b+2],z:perturb(relative(&truth[a],&truth[b]),i+1,0.005),h:[[0.;6];6]}
    }).collect();
    let mut cost=objective(&x,&mut es);
    for _ in 0..10 {
        let mut b=[0.;D];let mut d=[0.;D];for e in &mut es {linearize(&x,e,Some((&mut b,&mut d)));}
        let mut y=solve(&es,b,d,l);
        for i in 0..D {y[i]+=x[i];if i%3==2 {y[i]=wrap(y[i]);}}
        let c=objective(&y,&mut es);
        if c<cost {cost=c;x=y;l*=0.25;} else {l*=8.;}
    }
    std::iter::once(cost).chain(x).collect()
}
fn main() {
    let a=std::env::args().nth(1).expect("workload");
    let out=match &*a {"ukf"=>ukf(),"pf"=>pf(),"graph"=>graph(),_=>panic!("unknown workload")};
    let ints:Vec<_>=out.into_iter().map(|x|((x*100000.).round() as i64).to_string()).collect();
    println!("CHECK {}",ints.join(" "));
}
