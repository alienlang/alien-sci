//! Independent flat-buffer Rust FEM: stable COO->CSR and Jacobi/SSOR PCG.
use std::time::Instant;

const Q: [(f64,f64,f64);7] = [
    (1./3.,1./3.,0.1125), (0.47014206410511509,0.47014206410511509,0.06619707639425309),
    (0.05971587178976982,0.47014206410511509,0.06619707639425309),
    (0.47014206410511509,0.05971587178976982,0.06619707639425309),
    (0.10128650732345634,0.10128650732345634,0.062969590272413576),
    (0.79742698535308732,0.10128650732345634,0.062969590272413576),
    (0.10128650732345634,0.79742698535308732,0.062969590272413576),
];
const T: [f64;3] = [0.11270166537925831,0.5,0.88729833462074169];
const W: [f64;3] = [5./18.,4./9.,5./18.];
type Triplet=(i64,i64,f64);
struct Csr { ptr:Vec<i32>, col:Vec<i32>, diag:Vec<i32>, val:Vec<f64>, rhs:Vec<f64> }

fn counting(a:&[Triplet], b:&mut [Triplet], n:usize, row:bool) {
    let key=|t:Triplet| if row {t.0 as usize} else {t.1 as usize};
    let mut c=vec![0;n+1];
    for &t in a { c[key(t)+1]+=1; }
    for i in 0..n { c[i+1]+=c[i]; }
    for &t in a { let k=key(t); b[c[k]]=t; c[k]+=1; }
}

fn csr(mut coo:Vec<Triplet>, fixed:&[bool], mut rhs:Vec<f64>) -> Csr {
    let n=rhs.len();
    let mut tmp=vec![(0,0,0.);coo.len()];
    counting(&coo,&mut tmp,n,false); counting(&tmp,&mut coo,n,true);
    let (mut ptr,mut col,mut diag,mut val)=(vec![0;n+1],Vec::with_capacity(coo.len()),vec![-1;n],Vec::with_capacity(coo.len()));
    let mut k=0;
    for i in 0..n {
        while k<coo.len() && coo[k].0==i as i64 {
            let (_,j,mut v)=coo[k]; k+=1;
            while k<coo.len() && coo[k].0==i as i64 && coo[k].1==j { v+=coo[k].2; k+=1; }
            let jj=j as usize;
            if jj==i { diag[i]=val.len() as i32; }
            if jj==i || (!fixed[i] && !fixed[jj] && v!=0.) { col.push(j as i32); val.push(if fixed[i] {1.} else {v}); }
        }
        assert!(diag[i]>=0 && val[diag[i] as usize]>0.);
        if fixed[i] { rhs[i]=0.; }
        ptr[i+1]=val.len() as i32;
    }
    Csr{ptr,col,diag,val,rhs}
}

fn element(coords:[[f64;2];3], p2:bool, elastic:bool) -> ([f64;36],[f64;6]) {
    let [[x,y],[u,v],[s,t]]=coords;
    let (ax,ay,bx,by)=(u-x,v-y,s-x,t-y);
    let det=ax*by-ay*bx; assert!(det>0.);
    let gx=[(ay-by)/det,by/det,-ay/det]; let gy=[(bx-ax)/det,-bx/det,ax/det];
    let (mut mat,mut load)=([0.;36],[0.;6]);
    if elastic {
        let (e,nu)=(1000.,0.3); let d=e/((1.+nu)*(1.-nu)); let mu=0.5*e/(1.+nu);
        let g=[gx,gy];
        for i in 0..6 { for j in i..6 {
            let (p,q,a,b)=(i%2,j%2,i/2,j/2);
            let u=g[p][a]*g[q][b]; let v=g[1-p][a]*g[1-q][b];
            let x=0.5*det*((if p==q {d} else {d*nu})*u+mu*v);
            mat[i*6+j]=x; mat[j*6+i]=x;
        }}
    } else if !p2 {
        let mut k=0.;
        for (r,s,q) in Q { let w=det*q; k+=w; load[0]+=w*(1.-(r+s)); load[1]+=w*r; load[2]+=w*s; }
        for i in 0..3 { for j in i..3 { let x=k*(gx[i]*gx[j]+gy[i]*gy[j]); mat[i*3+j]=x; mat[j*3+i]=x; }}
    } else {
        for (r,s,q) in Q {
            let w=det*q; let l=[1.-(r+s),r,s]; let (mut x,mut y,mut v)=([0.;6],[0.;6],[0.;6]);
            for i in 0..3 {
                let j=(i+1)%3; let z=4.*l[i]-1.;
                v[i]=l[i]*(2.*l[i]-1.); x[i]=z*gx[i]; y[i]=z*gy[i];
                v[i+3]=4.*(l[i]*l[j]); x[i+3]=4.*(l[j]*gx[i]+l[i]*gx[j]); y[i+3]=4.*(l[j]*gy[i]+l[i]*gy[j]);
            }
            for i in 0..6 { load[i]+=w*v[i]; for j in i..6 { mat[i*6+j]+=w*(x[i]*x[j]+y[i]*y[j]); mat[j*6+i]=mat[i*6+j]; }}
        }
    }
    (mat,load)
}

fn assemble(work:&str) -> Csr {
    let (p2,elastic)=(work=="p2",work=="elastic");
    let nx=if p2||elastic {64} else {128}; let ny=if elastic {32} else {nx};
    let width=if p2 {6} else {3}; let d=if elastic {2} else {1}; let w=width*d;
    let n0=(nx+1)*(ny+1); let nodes=if p2 {(2*nx+1)*(2*ny+1)} else {n0};
    let mut xy=vec![[0.;2];nodes]; let mut seen=vec![0;3*n0]; let mut tris=Vec::with_capacity(2*nx*ny);
    let (x1,y0,y1)=if elastic {(4.,-0.5,0.5)} else {(1.,0.,1.)};
    for j in 0..=ny { for i in 0..=nx { xy[j*(nx+1)+i]=[i as f64/nx as f64*x1,j as f64/ny as f64+y0]; }}
    let mut next=n0;
    for j in 0..ny { for i in 0..nx {
        let a=j*(nx+1)+i; let c=a+nx+1;
        for ids in [[a,a+1,c+1],[a,c+1,c]] {
            let mut tri=[0i32;6];
            for k in 0..3 {
                let u=ids[k]; let v=ids[(k+1)%3]; tri[k]=u as i32;
                if p2 { let lo=u.min(v); let diff=u.max(v)-lo; let pos=lo+n0*if diff==1 {0} else if diff==nx+1 {1} else {2};
                    if seen[pos]==0 { seen[pos]=next; for l in 0..2 { xy[next][l]=0.5*(xy[u][l]+xy[v][l]); } next+=1; }
                    tri[k+3]=seen[pos] as i32;
                }
            }
            tris.push(tri);
        }
    }}
    assert_eq!(next,nodes);
    let (mut rhs,mut fixed)=(vec![0.;nodes*d],vec![false;nodes*d]);
    for (i,&[x,y]) in xy.iter().enumerate() { for c in 0..d { fixed[i*d+c]=x==0.||(!elastic&&(x==x1||y==y0||y==y1)); }}
    let ew=d*(if p2 {3} else {2}); let expected=tris.len()*w*w+2*(nx+ny)*ew*ew;
    let mut coo=Vec::with_capacity(expected);
    for t in &tris {
        let (a,b)=element([xy[t[0] as usize],xy[t[1] as usize],xy[t[2] as usize]],p2,elastic);
        for i in 0..w {
            let id=t[i/d] as usize*d+i%d; rhs[id]+=b[i];
            for j in 0..w { coo.push((id as i64,(t[j/d] as usize*d+j%d) as i64,a[i*w+j])); }
        }
    }
    for t in &tris { for q in 0..3 {
        let u=t[q] as usize; let v=t[(q+1)%3] as usize;
        let ([x,y],[vx,vy])=(xy[u],xy[v]);
        if !((x==vx&&(x==0.||x==x1))||(y==vy&&(y==y0||y==y1))) { continue; }
        let mut id=[0;4];
        for i in 0..ew { id[i]=d*(match i/d {0=>u,1=>v,_=>t[3+q] as usize})+i%d; }
        for i in 0..ew { for j in 0..ew { coo.push((id[i] as i64,id[j] as i64,0.)); }}
        if elastic && x==x1 && vx==x1 { for q in 0..3 {
            let y0=y+T[q]*(vy-y); let l=-6.*(0.25-y0*y0); let w=(vy-y).abs()*W[q];
            rhs[id[1]]+=w*(l*(1.-T[q])); rhs[id[3]]+=w*(l*T[q]);
        }}
    }}
    assert_eq!(coo.len(),expected); csr(coo,&fixed,rhs)
}

fn dot(a:&[f64],b:&[f64])->f64 { a.iter().zip(b).map(|(a,b)| a*b).sum() }
fn mul(a:&Csr,x:&[f64],q:&mut [f64]) {
    for (i,v) in q.iter_mut().enumerate() { *v=(a.ptr[i] as usize..a.ptr[i+1] as usize).map(|k|a.val[k]*x[a.col[k] as usize]).sum(); }
}
fn pre(a:&Csr,r:&[f64],z:&mut [f64],ssor:bool) {
    for (i,&ri) in r.iter().enumerate() {
        let mut s=ri; if ssor { for k in a.ptr[i] as usize..a.diag[i] as usize { s-=a.val[k]*z[a.col[k] as usize]; }}
        z[i]=s/a.val[a.diag[i] as usize];
    }
    if ssor { for i in (0..r.len()).rev() {
        let d=a.val[a.diag[i] as usize]; let mut s=d*z[i];
        for k in (a.diag[i] as usize+1..a.ptr[i+1] as usize).rev() { s-=a.val[k]*z[a.col[k] as usize]; }
        z[i]=s/d;
    }}
}
fn solve(work:&str)->(Vec<f64>,f64) {
    let a=assemble(work); let n=a.rhs.len(); let ssor=work=="p1";
    let (mut x,mut r,mut p,mut q,mut z)=(vec![0.;n],a.rhs.clone(),vec![0.;n],vec![0.;n],vec![0.;n]);
    let nb=dot(&r,&r).sqrt(); pre(&a,&r,&mut p,ssor); let mut rz=dot(&r,&p);
    for _ in 0..10000 {
        mul(&a,&p,&mut q); let aa=rz/dot(&p,&q);
        for i in 0..n { x[i]+=aa*p[i]; r[i]-=aa*q[i]; }
        if dot(&r,&r).sqrt()/nb<=1e-10 {
            mul(&a,&x,&mut q); for i in 0..n { r[i]=a.rhs[i]-q[i]; }
            let rel=dot(&r,&r).sqrt()/nb; if rel<=1e-10 { return (x,rel); }
            pre(&a,&r,&mut p,ssor); rz=dot(&r,&p); continue;
        }
        pre(&a,&r,&mut z,ssor); let next=dot(&r,&z); let beta=next/rz;
        for i in 0..n { p[i]=z[i]+beta*p[i]; } rz=next;
    }
    panic!("PCG did not converge");
}
fn main() {
    let w=std::env::args().nth(1).expect("workload"); assert!(matches!(w.as_str(),"p1"|"p2"|"elastic"));
    solve(&w); solve(&w);
    let start=Instant::now(); let (x,rel)=solve(&w); let ms=start.elapsed().as_secs_f64()*1000.;
    let (mut a,mut b,mut c)=(0.,0.,0.);
    for (i,&v) in x.iter().enumerate() { a+=v; b+=v*(1+i%101) as f64; c+=v*v; }
    let q=|s:f64|(1e7*s/x.len() as f64).round() as i64;
    println!("{ms:.9} {}:{}:{} {rel:.17e}",q(a),q(b),q(c));
}
