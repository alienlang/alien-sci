//! Rust comparison: native slices and a direct centered MAC / BGK discretization.
use std::time::Instant;

const CX: [isize; 9] = [0, 1, 0, -1, 0, 1, -1, -1, 1];
const CY: [isize; 9] = [0, 0, 1, 0, -1, 1, 1, -1, -1];
const OPP: [usize; 9] = [0, 3, 4, 1, 2, 7, 8, 5, 6];
type Solution = (f64, Vec<f64>, Vec<f64>, f64);

fn eq(q: usize, d: f64, b: f64, p: f64) -> f64 {
    let w = if q == 0 { 4.0 / 9.0 } else if q < 5 { 1.0 / 9.0 } else { 1.0 / 36.0 };
    (w*d) * (b + p*(3.0 + 4.5*p))
}
fn moment(f: &[f64], n: usize, i: usize) -> (f64,f64,f64) {
    let (a,e,b,w,c) = (f[i], f[n+i], f[2*n+i], f[3*n+i], f[4*n+i]);
    let (ne,nw,sw,se) = (f[5*n+i], f[6*n+i], f[7*n+i], f[8*n+i]);
    let d = (a+((e+b)+(w+c)))+((ne+nw)+(sw+se));
    (d, ((e+(ne+se))-(w+(nw+sw)))/d, ((b+(ne+nw))-(c+(sw+se)))/d)
}
fn open_x(z: &mut [f64;9], x: usize, width: usize) {
    let cross=0.5*(z[2]-z[4]);
    if x==0 {
        let j=(((z[0]+(z[2]+z[4]))+2.0*(z[3]+(z[6]+z[7])))/(1.0-0.04))*0.04;
        z[1]=z[3]+(2.0/3.0)*j; z[5]=z[7]+((1.0/6.0)*j-cross); z[8]=z[6]+((1.0/6.0)*j+cross);
    } else if x==width-1 {
        let j=((z[0]+(z[2]+z[4]))+2.0*(z[1]+(z[5]+z[8])))-1.0;
        z[3]=z[1]-(2.0/3.0)*j; z[6]=z[8]-((1.0/6.0)*j+cross); z[7]=z[5]+(cross-(1.0/6.0)*j);
    }
}
fn cylinder() -> Solution {
    const X:usize=192;const Y:usize=96;const M:usize=X*Y;
    let mut f=vec![0.0;9*M];let mut p=vec![0.0;9*M];let mut solid=vec![false;M];
    for i in 0..M {
        let x=(i%X) as f64+0.5-48.0;let y=(i/X) as f64+0.5-48.0;
        solid[i]=x*x+y*y<=144.0;
        if !solid[i] {for q in 0..9 {f[q*M+i]=eq(q,1.0,1.0-1.5*(0.04*0.04),0.04*CX[q] as f64);}}
    }
    for _ in 0..300 {
        for i in 0..M {if !solid[i] {
            let (d,u,v)=moment(&f,M,i); let b=1.0-1.5*(u*u+v*v);
            for q in 0..9 {let e=eq(q,d,b,u*CX[q] as f64+v*CY[q] as f64);p[q*M+i]=e+(1.0-1.0/0.62)*(f[q*M+i]-e);}
        }}
        for y in 0..Y {for x in 0..X {
            let i=y*X+x;
            if solid[i] {continue;}
            let mut z=[0.0;9];
            for q in 0..9 {
                let sy=y as isize-CY[q];let sx=((x as isize-CX[q]+X as isize) as usize)%X;
                let j=(sy.max(0) as usize)*X+sx;
                z[q]=if sy<0 || sy>=Y as isize || solid[j] {p[OPP[q]*M+i]} else {p[q*M+j]};
            }
            open_x(&mut z,x,X);
            for q in 0..9 {f[q*M+i]=z[q];}
        }}
    }
    let mut energy=0.0;
    for (i,&cell) in solid.iter().enumerate() {if !cell {let (d,u,v)=moment(&f,M,i);energy+=(0.5*d)*(u*u+v*v);}}
    (energy,f,Vec::new(),0.0)
}

const N:usize=64;
const W:usize=N+2;
const S:usize=W*W;
fn halo(a:&mut[f64],p:bool,u:bool) {
    for y in 1..=N {
        let i=y*W;
        a[i]=if p {a[i+N]} else if u {0.0} else {-a[i+1]};
        a[i+N+1]=if p {a[i+1]} else if u {0.0} else {-a[i+N]};
        if !p && u {a[i+N]=0.0;}
    }
    for x in 0..W {
        let i=N*W+x;
        a[x]=if p {a[i]} else if u {-a[W+x]} else {0.0};
        a[i+W]=if p {a[W+x]} else if u {2.0-a[i]} else {-a[i-W]};
        if !p && !u {a[i]=0.0;}
    }
}
fn predict(a:&[f64],i:usize,x:f64,y:f64,diff:f64,adv:f64)->f64 {
    let (m,l,r,b,t)=(a[i],a[i-1],a[i+1],a[i-W],a[i+W]);
    m+(diff*(((l+r)+(b+t))-4.0*m)-adv*(x*(0.5*(r-l))+y*(0.5*(t-b))))
}
fn flux(u:&[f64],v:&[f64],i:usize)->f64 {(u[i]-u[i-1])+(v[i]-v[i-W])}
fn sweep(p:&mut[f64],rhs:&[f64],periodic:bool,kind:usize,omega:f64)->f64 {
    let mut r:f64=0.0;
    for y in 1..=N {
        let yl=if y==1 && periodic {N} else {y-1};let yr=if y==N && periodic {1} else {y+1};
        let d=if !periodic && (y==1 || y==N) {3.0} else {4.0};
        let (start,hop)=if kind==2 {(1,1)} else {(1+((kind+y+1)&1),2)};
        for x in (start..=N).step_by(hop) {
            let i=y*W+x;
            let l=if x==1 && periodic {y*W+N} else {i-1};
            let h=if x==N && periodic {y*W+1} else {i+1};
            let diag=if !periodic && (x==1 || x==N) {d-1.0} else {d};
            let sum=(p[l]+p[h])+(p[yl*W+x]+p[yr*W+x]);
            if kind!=2 {p[i]+=omega*((sum-rhs[i])/diag-p[i]);} else {r=r.max(((sum-diag*p[i])-rhs[i]).abs());}
        }
    }
    r
}
fn mac(periodic:bool)->Solution {
    let pi=std::f64::consts::PI;
    let (h,dt,nu)=if periodic {(1.0,1.0,0.07)} else {(1.0/N as f64,0.002,0.01)};
    let (adv,diff,omega,k)=(dt/h,(nu/h)*(dt/h),2.0/(1.0+pi/N as f64),2.0*pi/N as f64);
    let mut u=vec![0.0;S];let mut v=vec![0.0;S];let mut p=vec![0.0;S];
    let mut a=vec![0.0;S];let mut b=vec![0.0;S];let mut rhs=vec![0.0;S];
    if periodic {for y in 1..=N {for x in 1..=N {
        let i=y*W+x;
        u[i]=0.01*((k*x as f64).sin()*(k*(y as f64-0.5)).cos());
        v[i]=-0.01*((k*(x as f64-0.5)).cos()*(k*y as f64).sin());
    }}}
    halo(&mut u,periodic,true);halo(&mut v,periodic,false);
    for _ in 0..150 {
        for y in 1..=N {for x in 1..=N {
            let i=y*W+x;
            if periodic || x<N {a[i]=predict(&u,i,u[i],0.25*((v[i]+v[i+1])+(v[i-W]+v[i-W+1])),diff,adv);}
            if periodic || y<N {b[i]=predict(&v,i,0.25*((u[i]+u[i-1])+(u[i+W]+u[i+W-1])),v[i],diff,adv);}
        }}
        halo(&mut a,periodic,true);halo(&mut b,periodic,false);
        for y in 1..=N {for x in 1..=N {let i=y*W+x;rhs[i]=flux(&a,&b,i);}}
        for it in (0..=20000).step_by(8) {
            if sweep(&mut p,&rhs,periodic,2,omega)<2.5e-9*h {break;}
            assert!(it<20000,"Poisson budget");
            for _ in 0..8 {sweep(&mut p,&rhs,periodic,0,omega);sweep(&mut p,&rhs,periodic,1,omega);}
        }
        for y in 1..=N {for x in 1..=N {
            let i=y*W+x;
            let gx=if x==N {y*W+1} else {i+1};let gy=if y==N {W+x} else {i+W};
            if periodic || x<N {u[i]=a[i]-(p[gx]-p[i]);}
            if periodic || y<N {v[i]=b[i]-(p[gy]-p[i]);}
        }}
        halo(&mut u,periodic,true);halo(&mut v,periodic,false);
    }
    let (mut e,mut r)=(0.0,0.0_f64);
    for y in 1..=N {for x in 1..=N {let i=y*W+x;let xx=0.5*(u[i]+u[i-1]);let yy=0.5*(v[i]+v[i-W]);e+=xx*xx+yy*yy;r=r.max(flux(&u,&v,i).abs());}}
    ((0.5*h)*(h*e),u,v,r/h)
}
fn quant(x:f64)->i64 {assert!(x.is_finite());(x*1e7).round() as i64}
fn checksum(a:&[f64])->String {
    let (mut s,mut w)=(0.0,0.0);
    for (i,&x) in a.iter().enumerate() {s+=x;w+=x*(1+i%101) as f64;}
    format!(":{}:{}",quant(s/a.len() as f64),quant(w/a.len() as f64))
}
fn main() {
    let work=std::env::args().nth(1).unwrap_or_default();
    if !["cylinder","cavity","taylor"].contains(&work.as_str()) {std::process::exit(2);}
    let solve=|| if work=="cylinder" {cylinder()} else {mac(work=="taylor")};
    std::hint::black_box(solve());
    let start=Instant::now();let (e,a,b,d)=solve();let ms=start.elapsed().as_secs_f64()*1000.0;
    let t=if b.is_empty() {String::new()} else {checksum(&b)};
    println!("{ms:.9} {}{}{t} {d:.10e}",quant(e),checksum(&a));
}
