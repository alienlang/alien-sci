// Native Rust reference for the same binary64 stencils and indexed queue.
use std::time::Instant;
const INF: f64 = 1e100;
fn sq(x: f64) -> f64 { x*x }
fn fixture(w: usize, level: bool) -> Vec<f64> {
    (0..w*w).map(|i| {
        let (x,y)=(i%w,i/w);
        if level { sq(1.0-sq((x as f64-64.0)*0.015625))*sq(1.0-sq((y as f64-64.0)*0.015625))-0.25 }
        else if x>0 && x%37==0 && y%56<40 { 0.0 }
        else { 1.0+0.125*((13*x+7*y)&7) as f64 }
    }).collect()
}
fn near(w: usize,i: usize,axis: usize,d: i32) -> Option<usize> {
    let (j,s)=if axis==0 {(i%w,1)} else {(i/w,w)};
    let k=j as i32+d;
    if k>=0 && k<w as i32 { Some((i as i32+d*s as i32) as usize) } else { None }
}
fn accepted(v: &[f64],p: Option<&[i32]>,i: Option<usize>) -> f64 {
    i.filter(|&j|p.map_or(true,|q|q[j]==-2)).map_or(INF,|j|v[j])
}
fn axis(v: &[f64],p: Option<&[i32]>,w: usize,i: usize,ax: usize,second: bool) -> (f64,f64) {
    let a=accepted(v,p,near(w,i,ax,-1));
    let b=accepted(v,p,near(w,i,ax,1));
    let (m,d)=if a<=b {(a,-2)} else {(b,2)};
    if second {
        let tail=accepted(v,p,near(w,i,ax,d));
        if tail<m && m<INF { return (m+(m-tail)/3.0,2.25); }
    }
    (m,1.0)
}
fn update(v: &[f64],p: Option<&[i32]>,w: usize,i: usize,f: f64,second: bool) -> f64 {
    let a=axis(v,p,w,i,0,second);
    let b=axis(v,p,w,i,1,second);
    let ((x,wx),(y,wy))=if a.0<=b.0 {(a,b)} else {(b,a)};
    if x==INF { return INF; }
    let s=(1.0/w as f64)/f;
    let d=y-x;
    let c=sq(s)-wx*sq(d);
    if c<=0.0 { x+s/wx.sqrt() }
    else { let p=wx*d; y+c/(p+(sq(p)+(wx+wy)*c).sqrt()) }
}
struct Heap { ids: Vec<usize>, pos: Vec<i32>, len: usize }
fn prior(v: &[f64],i: usize,j: usize) -> bool { v[i]<v[j] || (v[i]==v[j] && i<j) }
impl Heap {
    fn place(&mut self,k: usize,i: usize) { self.ids[k]=i; self.pos[i]=k as i32; }
    fn up(&mut self,v: &[f64],mut k: usize,i: usize) {
        while k>0 {
            let j=(k-1)/2;
            let a=self.ids[j];
            if !prior(v,i,a) { break; }
            self.place(k,a); k=j;
        }
        self.place(k,i);
    }
    fn down(&mut self,v: &[f64],mut k: usize,i: usize) {
        loop {
            let l=2*k+1;
            if l>=self.len { break; }
            let j=if l+1<self.len && prior(v,self.ids[l+1],self.ids[l]) {l+1} else {l};
            let a=self.ids[j];
            if !prior(v,a,i) { break; }
            self.place(k,a); k=j;
        }
        self.place(k,i);
    }
}
fn march(f: &[f64],w: usize) -> Vec<f64> {
    let n=f.len();
    let mut v=vec![INF;n];
    let mut h=Heap{ids:vec![0;n],pos:vec![-1;n],len:1};
    h.pos[0]=0; v[0]=0.0;
    while h.len>0 {
        let i=h.ids[0];
        h.len-=1; h.pos[i]=-2;
        if h.len>0 { let last=h.ids[h.len]; h.down(&v,0,last); }
        for k in 0..4 {
            if let Some(j)=near(w,i,k/2,if k&1==0 {-1}else{1}) {
                let p=h.pos[j];
                if p==-2 || f[j]==0.0 { continue; }
                let a=update(&v,Some(&h.pos),w,j,f[j],true);
                let old=v[j];
                if a==old { continue; }
                v[j]=a;
                if p==-1 { let end=h.len; h.len+=1; h.up(&v,end,j); }
                else if a<old { h.up(&v,p as usize,j); }
                else { h.down(&v,p as usize,j); }
            }
        }
    }
    v
}
fn sweep(f: &[f64],w: usize) -> Vec<f64> {
    let mut v=vec![INF;f.len()]; v[0]=0.0;
    for _ in 0..2 {
        let mut changed=false;
        for dir in 0..4 {
            for j in 0..f.len() {
                let (x,y)=(j%w,j/w);
                let i=if dir&1==0 {x} else {w-1-x} + w*(if dir&2==0 {y} else {w-1-y});
                if i==0 || f[i]==0.0 { continue; }
                let a=update(&v,None,w,i,f[i],false);
                if a<v[i] { v[i]=a; changed=true; }
            }
        }
        if !changed { break; }
    }
    v
}
fn weno(a: f64,b: f64,c: f64,d: f64,e: f64) -> f64 {
    let eps=1e-99+1e-6*sq(a).max(sq(b)).max(sq(c)).max(sq(d)).max(sq(e));
    let s0=eps+(1.0833333333333333*sq((a-2.0*b)+c)+0.25*sq((a-4.0*b)+3.0*c));
    let s1=eps+(1.0833333333333333*sq((b-2.0*c)+d)+0.25*sq(b-d));
    let s2=eps+(1.0833333333333333*sq((c-2.0*d)+e)+0.25*sq((3.0*c-4.0*d)+e));
    let m=s0.min(s1).min(s2);
    let (w0,w1,w2)=(0.1*sq(m/s0),0.6*sq(m/s1),0.3*sq(m/s2));
    let (p0,p1,p2)=((2.0*a-7.0*b)+11.0*c,(-b+5.0*c)+2.0*d,(2.0*c+5.0*d)-e);
    ((w0*p0+w1*p1)+w2*p2)/(6.0*((w0+w1)+w2))
}
fn flux(u: &[f64],i: usize,j: usize,s: usize,w: usize,speed: f64) -> f64 {
    let d=if speed>0.0 {1} else {-1};
    let m=(d*w as i32) as f64;
    let at=|delta: i32| {
        let k=j as i32+delta;
        let z=if k<0 {delta+w as i32} else if k>=w as i32 {delta-w as i32} else {delta};
        u[(i as i32+s as i32*z) as usize]
    };
    let (a,b,c,z,p,q)=(at(-3*d),at(-2*d),at(-d),u[i],at(d),at(2*d));
    speed*weno(m*(b-a),m*(c-b),m*(z-c),m*(p-z),m*(q-p))
}
fn stage(b: &[f64],u: &[f64],w: usize,mix: f64) -> Vec<f64> {
    (0..u.len()).map(|i| {
        let f=0.0-(flux(u,i,i%w,1,w,0.625)+flux(u,i,i/w,w,w,-0.375));
        b[i]+mix*((u[i]-b[i])+0.00390625*f)
    }).collect()
}
fn advect(u: &[f64],w: usize) -> Vec<f64> {
    let mut v=u.to_vec();
    for _ in 0..40 {
        let a=stage(&v,&v,w,1.0);
        let b=stage(&v,&a,w,0.25);
        v=stage(&v,&b,w,0.6666666666666666);
    }
    v
}
fn checksum(v: &[f64]) -> u32 {
    v.iter().fold(2166136261,|h,&x| {
        assert!(x.is_finite());
        let q=if x==INF {i32::MIN} else {(1e6*x+0.5).floor() as i32};
        (h^q as u32).wrapping_mul(16777619)
    })
}
fn main() {
    let job=std::env::args().nth(1).expect("workload");
    let (w,solve): (_,fn(&[f64],usize)->Vec<f64>)=match job.as_str() {
        "fmm"=>(256,march), "fsm"=>(256,sweep), "weno"=>(128,advect), _=>std::process::exit(2)
    };
    let f=fixture(w,w==128);
    let expected=checksum(&solve(&f,w));
    let start=Instant::now();
    let out=solve(&f,w);
    let ms=start.elapsed().as_secs_f64()*1000.0;
    let got=checksum(&out);
    assert_eq!(got,expected);
    println!("{job} {ms:.9} {got}");
}
