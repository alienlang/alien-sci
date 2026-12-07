//! Binary64 benchmarks with checked CSR, a transposed scatter, and zero-padded radix-2 FBP.
use std::{env, f64::consts::PI, fs, path::Path, time::Instant};

#[derive(Clone, Copy)]
struct Shape { nx: usize, nd: usize, nv: usize }
impl Shape {
    fn n(self) -> usize { self.nx * self.nx }
    fn nr(self) -> usize { self.nd * self.nv }
    fn angle(self, i: usize) -> f64 { i as f64 * (PI / self.nv as f64) }
}
struct Plan { s: Shape, off: Vec<u32>, pix: Vec<u32>, w: Vec<f64> }
fn datum(i: usize) -> f64 { 0.125 + ((313*i+17)%997) as f64 / 997.0 }
fn coord(i: usize, n: usize, d: f64) -> f64 { d*(i as f64-0.5*(n-1) as f64) }
impl Plan {
    fn load(dir: &str, work: &str) -> Self {
        let f = fs::read(Path::new(dir).join(format!("{work}.bin"))).unwrap();
        let u = |j| u32::from_le_bytes(f[j..j+4].try_into().unwrap());
        let s = Shape { nx:u(0) as usize, nd:u(4) as usize, nv:u(8) as usize };
        let nz=u(12) as usize;
        let off=(0..=s.nr()).map(|j|u(16+4*j)).collect();
        let p=16+4*(s.nr()+1);
        let pix=(0..nz).map(|j|u(p+4*j)).collect();
        let b=(p+4*nz+7)&!7;
        let w=(0..nz).map(|j|f64::from_le_bytes(f[b+8*j..b+8*j+8].try_into().unwrap())).collect();
        Self {s,off,pix,w}
    }
    fn validate_input(&self, x: &[f64]) {
        assert!(x.iter().all(|q|q.is_finite()));
        assert!(self.off[0]==0 && self.off[self.s.nr()] as usize==self.w.len());
    }
    fn forward(&self, x: &[f64]) -> Vec<f64> {
        self.validate_input(x);
        self.off.windows(2).map(|r| {
            assert!(r[0]<=r[1] && r[1] as usize<=self.w.len());
            let mut y=0.0;
            for j in r[0] as usize..r[1] as usize {
                let k=self.pix[j] as usize; let w=self.w[j];
                assert!(k<x.len() && w>0.0 && w.is_finite()); y+=w*x[k];
            }
            assert!(y.is_finite()); y
        }).collect()
    }
    fn back(&self,y: &[f64]) -> Vec<f64> {
        self.validate_input(y);
        let mut x=vec![0.0;self.s.n()];
        for (i,r) in self.off.windows(2).enumerate() {
            assert!(r[0]<=r[1] && r[1] as usize<=self.w.len());
            for j in r[0] as usize..r[1] as usize {
                let k=self.pix[j] as usize; let w=self.w[j];
                assert!(k<x.len() && w>0.0 && w.is_finite()); x[k]+=w*y[i];
            }
        }
        assert!(x.iter().all(|q|q.is_finite())); x
    }
    fn mlem(&self,y: &[f64]) -> Vec<f64> {
        let mut x=vec![1.0;self.s.n()];
        let sens=self.back(&vec![1.0;self.s.nr()]);
        for _ in 0..20 {
            let mut w=self.forward(&x);
            for (p,&v) in w.iter_mut().zip(y) { assert!(v==0.0 || *p>0.0); *p=if v==0.0 {0.0} else {v / *p}; }
            let g=self.back(&w);
            for (v,(&b,&s)) in x.iter_mut().zip(g.iter().zip(&sens)) { *v=if s>0.0 {*v*(b/s)} else {0.0}; }
        }
        x
    }
}
fn fft(re:&mut[f64],im:&mut[f64],cs:&[f64],ss:&[f64],inv:bool) {
    let n=re.len(); let mut j=0;
    for i in 1..n {
        let mut b=n>>1; while j&b!=0 {j^=b; b>>=1;} j^=b;
        if i<j {re.swap(i,j); im.swap(i,j);}
    }
    let mut m=2;
    while m<=n {
        for i in (0..n).step_by(m) {
            for j in 0..m/2 {
                let a=i+j; let b=a+m/2; let k=j*(2*n/m);
                let c=cs[k]; let s=if inv {-ss[k]} else {ss[k]};
                let x=c*re[b]-s*im[b]; let y=s*re[b]+c*im[b];
                re[b]=re[a]-x; im[b]=im[a]-y; re[a]+=x; im[a]+=y;
            }
        }
        m*=2;
    }
    if inv {for (x,y) in re.iter_mut().zip(im) {*x/=n as f64; *y/=n as f64;}}
}
// Two real lane streams fit in one half-length complex transform.
fn rfft(x:&[f64],re:&mut[f64],im:&mut[f64],xr:&mut[f64],xi:&mut[f64],cs:&[f64],ss:&[f64]) {
    let m=re.len();
    for j in 0..m {re[j]=*x.get(2*j).unwrap_or(&0.0); im[j]=*x.get(2*j+1).unwrap_or(&0.0);}
    fft(re,im,cs,ss,false);
    xr[0]=re[0]+im[0]; xr[m]=re[0]-im[0]; xi[0]=0.0; xi[m]=0.0;
    for j in 1..m {
        let er=0.5*(re[j]+re[m-j]); let ei=0.5*(im[j]-im[m-j]);
        let or0=0.5*(im[j]+im[m-j]); let oi=0.5*(re[m-j]-re[j]);
        xr[j]=er+(cs[j]*or0-ss[j]*oi); xi[j]=ei+(ss[j]*or0+cs[j]*oi);
    }
}
fn irfft(x:&mut[f64],re:&mut[f64],im:&mut[f64],xr:&[f64],xi:&[f64],cs:&[f64],ss:&[f64]) {
    let m=re.len();
    for j in 0..m {
        let er=0.5*(xr[j]+xr[m-j]); let ei=0.5*(xi[j]-xi[m-j]);
        let dr=0.5*(xr[j]-xr[m-j]); let di=0.5*(xi[j]+xi[m-j]);
        re[j]=er-(cs[j]*di-ss[j]*dr); im[j]=ei+(cs[j]*dr+ss[j]*di);
    }
    fft(re,im,cs,ss,true);
    for (j,q) in x.iter_mut().enumerate() {*q=if j&1==0 {re[j/2]} else {im[j/2]};}
}
fn fbp(s:Shape,y:&[f64]) -> Vec<f64> {
    let n=(2*s.nd).next_power_of_two().max(4); let m=n/2; let d=2.0/s.nx as f64;
    let cs:Vec<_>=(0..=m).map(|i|(-2.0*PI*i as f64/n as f64).cos()).collect();
    let ss:Vec<_>=(0..=m).map(|i|(-2.0*PI*i as f64/n as f64).sin()).collect();
    let mut h=vec![0.0;m+1]; let mut re=vec![0.0;m]; let mut im=vec![0.0;m];
    let mut xr=vec![0.0;m+1]; let mut xi=vec![0.0;m+1]; let mut kernel=vec![0.0;n];
    let mut v=vec![0.0;s.nr()];
    kernel[0]=0.25/d;
    for i in (1..s.nd).step_by(2) {let q=PI*i as f64; kernel[i]=-1.0/(d*(q*q)); kernel[n-i]=kernel[i];}
    rfft(&kernel,&mut re,&mut im,&mut h,&mut xi,&cs,&ss);
    for (inputs,output) in y.chunks_exact(s.nd).zip(v.chunks_exact_mut(s.nd)) {
        rfft(inputs,&mut re,&mut im,&mut xr,&mut xi,&cs,&ss);
        for i in 0..=m {xr[i]*=h[i]; xi[i]*=h[i];}
        irfft(output,&mut re,&mut im,&xr,&xi,&cs,&ss);
    }
    let a:Vec<_>=(0..s.nv).map(|j|{let q=s.angle(j);(q.cos(),q.sin())}).collect();
    (0..s.n()).map(|i|{
        let x=coord(i%s.nx,s.nx,d);let y=coord(i/s.nx,s.nx,d);
        a.iter().enumerate().fold(0.0, |sum,(j,&(c,z))|{
            let q=0.5*(s.nd-1) as f64+(x*c+y*z)/d;
            if q<=-1.0 || q>=s.nd as f64 {return sum;}
            let k=q.floor() as isize;let f=q-k as f64;
            let u=if k>=0 {v[j*s.nd+k as usize]} else {0.0};
            let w=if ((k+1) as usize)<s.nd {v[j*s.nd+(k+1) as usize]} else {0.0};
            sum+((1.0-f)*u+f*w)*(PI/s.nv as f64)
        })
    }).collect()
}
fn main() {
    let a:Vec<_>=env::args().collect(); let mode=&a[2];
    let p=if mode=="fbp" {None} else {Some(Plan::load(&a[1],mode))};
    let s=p.as_ref().map_or(Shape{nx:128,nd:185,nv:180},|p|p.s);
    let x:Vec<_>=(0..s.n()).map(datum).collect();
    let y=if mode=="mlem" {p.as_ref().unwrap().forward(&x)} else {(0..s.nr()).map(datum).collect()};
    let run=||match mode.as_str() {"fbp"=>fbp(s,&y),"mlem"=>p.as_ref().unwrap().mlem(&y),"forward"=>p.as_ref().unwrap().forward(&x),_=>panic!("workload")};
    std::hint::black_box(run()); let start=Instant::now();let w=run();let ns=start.elapsed().as_nanos();
    let h=w.iter().fold(2166136261u32,|h,&x| (h^((x*8192.0+0.5).floor() as i32 as u32)).wrapping_mul(16777619));
    println!("CHECK {h} {} {ns}",w.len());
}
