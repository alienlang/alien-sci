//! Independent std-only Rust baseline for the same three N-body workloads.
use std::{fs, time::Instant};

const NB: usize = 16384;
const NF: usize = 8192;
const NY: usize = 128;
const P: usize = 11;
const SIDE: usize = 32;
const NEAR: isize = 4;
const EPS2: f64 = 0.02 * 0.02;

fn sq(x: f64) -> f64 { x * x }
fn norm2(x: f64, y: f64, z: f64) -> f64 { (sq(x) + sq(y)) + sq(z) }

#[derive(Clone, Copy, Default)]
struct Node { lo: usize, hi: usize, skip: i32, c: [f64; 3], mass: f64, r2: f64 }

fn partition(x: &[[f64; 3]], ids: &mut [usize], mut a: usize, mut b: usize, axis: usize, mid: f64) -> usize {
    while a < b {
        if x[ids[a]][axis] <= mid { a += 1; }
        else { b -= 1; ids.swap(a, b); }
    }
    a
}

fn tree_build(x: &[[f64; 3]], m: &[f64], ids: &mut [usize], t: &mut Vec<Node>, lo: usize, hi: usize, d: usize) {
    let j = t.len();
    t.push(Node::default());
    let (mut a, mut b) = ([f64::INFINITY; 3], [f64::NEG_INFINITY; 3]);
    for &i in &ids[lo..hi] {
        for k in 0..3 { a[k] = a[k].min(x[i][k]); b[k] = b[k].max(x[i][k]); }
    }
    let mid: [f64; 3] = std::array::from_fn(|k| {
        let z = a[k] + 0.5*(b[k]-a[k]); if z < b[k] { z } else { a[k] }
    });
    let leaf = d == 0 || hi-lo <= 8 || a == b;
    if !leaf {
        let cut = partition(x, ids, lo, hi, 0, mid[0]);
        for (l,h) in [(lo,cut),(cut,hi)] {
            let y = partition(x,ids,l,h,1,mid[1]);
            for (l,h) in [(l,y),(y,h)] {
                let z = partition(x,ids,l,h,2,mid[2]);
                if l < z { tree_build(x,m,ids,t,l,z,d-1); }
                if z < h { tree_build(x,m,ids,t,z,h,d-1); }
            }
        }
    }
    let skip = t.len() as i32;
    let n = &mut t[j];
    n.lo = lo; n.hi = hi; n.skip = if leaf { -skip } else { skip };
    for &i in &ids[lo..hi] {
        n.mass += m[i];
        for k in 0..3 { n.c[k] += m[i]*x[i][k]; }
    }
    let rad: [f64;3] = std::array::from_fn(|k| {
        n.c[k] /= n.mass; (n.c[k]-a[k]).max(b[k]-n.c[k])
    });
    n.r2 = norm2(rad[0],rad[1],rad[2]);
}

fn add(a: &mut [f64;4], x: f64,y:f64,z:f64,m:f64) {
    let r = norm2(x,y,z)+EPS2; let u=m/r.sqrt(); let k=u/r;
    a[0]+=x*k; a[1]+=y*k; a[2]+=z*k; a[3]-=u;
}

fn barnes_hut(x:&[[f64;3]],m:&[f64]) -> Vec<[f64;4]> {
    let mut ids: Vec<_>=(0..x.len()).collect();
    let mut tree=Vec::with_capacity(2*x.len());
    tree_build(x,m,&mut ids,&mut tree,0,x.len(),32);
    x.iter().enumerate().map(|(i,&[x0,y0,z0])| {
        let mut a=[0.;4]; let mut j=0;
        while j<tree.len() {
            let n=tree[j];
            if n.skip<0 {
                for &k in &ids[n.lo..n.hi] { if k!=i { add(&mut a,x[k][0]-x0,x[k][1]-y0,x[k][2]-z0,m[k]); } }
                j=(-n.skip) as usize;
            } else {
                let (u,v,w)=(n.c[0]-x0,n.c[1]-y0,n.c[2]-z0); let d2=norm2(u,v,w);
                if d2>n.r2 && 4.*n.r2<0.25*d2 { add(&mut a,u,v,w,n.mass);j=n.skip as usize; }
                else { j+=1; }
            }
        }
        a
    }).collect()
}

#[derive(Clone, Copy, Default)]
struct C(f64,f64);
impl std::ops::Add for C {
    type Output=Self;
    fn add(self,v:Self)->Self { C(self.0+v.0,self.1+v.1) }
}
impl std::ops::Mul for C {
    type Output=Self;
    fn mul(self,v:Self)->Self { C(self.0*v.0-self.1*v.1,self.0*v.1+self.1*v.0) }
}
impl C { fn scale(self,a:f64)->Self { C(self.0*a,self.1*a) } }
type Series=[C;P];
type Tile=[[C;P];P];
#[derive(Clone, Copy, Default)]
struct Box2 { m: Series, l: Series, used:bool }

fn choose(n:usize,k:usize)->f64 { (1..=k).fold(1.,|a,j| a*((n-k+j) as f64)/(j as f64)) }

fn matrix(mode:i32,z:C,logd:f64)->Tile {
    let mut w=[C(1.,0.);2*P-1];
    for j in 1..w.len() { w[j]=w[j-1]*z; }
    std::array::from_fn(|k| std::array::from_fn(|j| match mode {
        0 if j<=k => w[k-j].scale(choose(k,j)/((1<<j) as f64)),
        1 if k<=j => w[j-k].scale(choose(j,k)/((1<<k) as f64)),
        2 if k==0 && j==0 => C(logd,0.),
        2 => {
            let a=if j==0 { 1./(k as f64) } else { choose(k+j-1,k)/(j as f64) };
            w[j+k].scale(if k%2==0 { -a } else { a })
        }
        _ => C::default(),
    }))
}

fn translate(dst:&mut Series,a:&Tile,src:&Series) {
    for (v,row) in dst.iter_mut().zip(a) {
        *v=*v+row.iter().zip(src).fold(C::default(),|z,(&w,&c)| z+w*c);
    }
}

fn stencil(lo:isize,hi:isize,side:usize)->std::ops::Range<usize> {
    lo.max(0) as usize .. hi.min(side as isize) as usize
}
fn cell(x:f64)->usize { (x as usize).min(SIDE-1) }

fn upward(levels:&mut [Vec<Box2>],up:&[Tile;4]) {
    for d in (0..5).rev() {
        let (left,right)=levels.split_at_mut(d+1); let (cur,child)=(&mut left[d],&right[0]);
        let s=1usize<<d;
        for y in 0..s { for x in 0..s {
            let b=&mut cur[y*s+x];
            for (k,a) in up.iter().enumerate() {
                let c=&child[(2*y+k/2)*2*s+2*x+k%2];
                if c.used { b.used=true; translate(&mut b.m,a,&c.m); }
            }
        } }
    }
}

fn downward(levels:&mut [Vec<Box2>],down:&[Tile;4],kern:&[Tile],width:f64) {
    for d in 3..=5 {
        let (left,right)=levels.split_at_mut(d); let (prev,cur)=(&left[d-1],&mut right[0]);
        let s=1usize<<d; let logh=(width/s as f64).ln();
        for y in 0..s { for x in 0..s {
            let id=y*s+x;
            if !cur[id].used { continue; }
            let (px,py)=(x as isize/2,y as isize/2);
            let mut l=[C::default();P];
            if s>8 { translate(&mut l,&down[x%2+2*(y%2)],&prev[py as usize*(s/2)+px as usize].l); }
            for yy in stencil(2*(py-NEAR),2*(py+NEAR+1),s) {
                for xx in stencil(2*(px-NEAR),2*(px+NEAR+1),s) {
                    let a=&cur[yy*s+xx]; let (dx,dy)=(x as isize-xx as isize,y as isize-yy as isize);
                    if !a.used || (dx.abs()<=NEAR && dy.abs()<=NEAR) { continue; }
                    translate(&mut l,&kern[((dy+9)*19+dx+9) as usize],&a.m);
                    l[0].0+=a.m[0].0*logh;
                }
            }
            cur[id].l=l;
        } }
    }
}

fn fmm(xy:&[[f64;2]],q:&[f64])->Vec<[f64;3]> {
    let mut levels:Vec<_>=(0..6).map(|d| vec![Box2::default();1<<(2*d)]).collect();
    let mut bucket=vec![Vec::new();SIDE*SIDE];
    let (mut x0,mut y0,mut x1,mut y1)=(f64::INFINITY,f64::INFINITY,f64::NEG_INFINITY,f64::NEG_INFINITY);
    for &[u,v] in xy { x0=x0.min(u);y0=y0.min(v);x1=x1.max(u);y1=y1.max(v); }
    let width=(x1-x0).max(y1-y0); let s=SIDE as f64/width;
    for (i,&[u,v]) in xy.iter().enumerate() {
        let (a,b)=((u-x0)*s,(v-y0)*s); let (x,y)=(cell(a),cell(b));
        let j=y*SIDE+x; bucket[j].push(i); levels[5][j].used=true;
        let mut z=C(q[i],0.); let shift=C(a-(x as f64+0.5),b-(y as f64+0.5));
        for w in &mut levels[5][j].m { *w=*w+z; z=z*shift; }
    }
    let quadrant=|k:usize| C(k as f64%2.*0.5-0.25,(k/2) as f64*0.5-0.25);
    let up=std::array::from_fn(|k| matrix(0,quadrant(k),0.));
    let down=std::array::from_fn(|k| matrix(1,quadrant(k),0.));
    let mut kern=vec![[[C::default();P];P];361];
    for y in -9isize..=9 { for x in -9isize..=9 {
        if x.abs()<=NEAR && y.abs()<=NEAR { continue; }
        let d=(x*x+y*y) as f64;
        kern[((y+9)*19+x+9) as usize]=matrix(2,C(x as f64/d,-(y as f64)/d),0.5*d.ln());
    } }
    upward(&mut levels,&up); downward(&mut levels,&down,&kern,width);
    xy.iter().enumerate().map(|(i,&[tx,ty])| {
        let (u,v)=((tx-x0)*s,(ty-y0)*s); let (x,y)=(cell(u) as isize,cell(v) as isize);
        let z=C(u-(x as f64+0.5),v-(y as f64+0.5)); let l=&levels[5][y as usize*SIDE+x as usize].l;
        let (mut a,mut d)=(C::default(),C::default());
        for &k in l.iter().rev() { d=a+z*d; a=k+z*a; }
        let (mut ex,mut ey,mut phi)=(s*d.0,-s*d.1,a.0);
        for yy in stencil(y-NEAR,y+NEAR+1,SIDE) { for xx in stencil(x-NEAR,x+NEAR+1,SIDE) {
            for &h in &bucket[yy*SIDE+xx] { if h!=i {
                let (dx,dy)=(tx-xy[h][0],ty-xy[h][1]); let r=sq(dx)+sq(dy); let k=q[h]/r;
                ex+=dx*k; ey+=dy*k; phi+=q[h]*(0.5*r.ln());
            } }
        } }
        [ex,ey,-phi]
    }).collect()
}

fn direct(x:&[[f64;3]],m:&[f64],g:&mut [[f64;3]]) {
    for (i,&[a,b,c]) in x.iter().enumerate() {
        let mut f=[0.;4];
        for (j,&[u,v,w]) in x.iter().enumerate() { if j!=i { add(&mut f,u-a,v-b,w-c,m[j]); } }
        g[i]=[f[0],f[1],f[2]];
    }
}

fn yoshida(x:&mut [[f64;3]],v:&mut [[f64;3]],m:&[f64]) {
    let mut g=[[0.;3];NY];
    let (h1,h0)=(1.3512071919596578*0.001,-1.7024143839193153*0.001);
    let (o,b)=(0.5*h1,0.5*(h1+h0));
    direct(x,m,&mut g);
    for _ in 0..500 {
        for (k,h) in [(o,h1),(b,h0),(b,h1)] {
            for i in 0..NY { for d in 0..3 { v[i][d]+=k*g[i][d]; x[i][d]+=h*v[i][d]; } }
            direct(x,m,&mut g);
        }
        for i in 0..NY { for d in 0..3 { v[i][d]+=o*g[i][d]; } }
    }
}

fn energy(x:&[[f64;3]],v:&[[f64;3]],m:&[f64])->f64 {
    let (mut a,mut b)=(0.,0.);
    for i in 0..NY {
        a+=0.5*m[i]*norm2(v[i][0],v[i][1],v[i][2]);
        for j in i+1..NY {
            let d=norm2(x[j][0]-x[i][0],x[j][1]-x[i][1],x[j][2]-x[i][2]);
            b-=m[i]*m[j]/(d+EPS2).sqrt();
        }
    }
    a+b
}

fn digest<const N:usize>(a:&[[f64;N]],s:f64)->u32 {
    a.iter().flatten().fold(2166136261,|h,&x| {
        assert!(x.is_finite()); (h^((x*s) as i64 as u32)).wrapping_mul(16777619)
    })
}

fn points<const N:usize>(x:&[f64])->Vec<[f64;N]> { x.chunks_exact(N).map(|c| c.try_into().unwrap()).collect() }

fn main() {
    let bytes=fs::read(std::env::args_os().nth(1).expect("fixture path")).unwrap();
    assert_eq!(bytes.len(),8*(4*NB+3*NF+7*NY));
    let x:Vec<_>=bytes.chunks_exact(8).map(|w| f64::from_le_bytes(w.try_into().unwrap())).collect();
    let (b,f)=(4*NB,4*NB+3*NF);
    let p=points::<3>(&x[..3*NB]); let xy=points::<2>(&x[b..b+2*NF]);
    let mut q=points::<3>(&x[f..f+3*NY]); let mut v=points::<3>(&x[f+3*NY..f+6*NY]); let m=&x[f+6*NY..];
    let t0=Instant::now(); let a=barnes_hut(&p,&x[3*NB..b]); let t1=Instant::now();
    let b=fmm(&xy,&x[b+2*NF..f]); let t2=Instant::now();
    yoshida(&mut q,&mut v,m); let t3=Instant::now();
    println!("{} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),
        digest(&a,1e5),digest(&b,100.),(energy(&q,&v,m)*1e12) as i64);
}
