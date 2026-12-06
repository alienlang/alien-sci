// Independent dense MNA reference, using slices for active rows.
const TAU: f64 = 2.0 * std::f64::consts::PI;
fn fold(h: i64, v: f64) -> i64 { (h * 65599 + (v * 1e7).round() as i64) & 2147483647 }

struct System { n: usize, a: Vec<f64> }
impl System {
    fn new(n: usize) -> Self { Self { n, a: vec![0.0; n * (n + 1)] } }
    fn put(&mut self, r: usize, c: usize, v: f64) { self.a[r * (self.n + 1) + c] += v; }
    fn coef(&mut self, r: usize, c: usize, v: f64) { if r != 0 && c != 0 { self.put(r, c, v); } }
    fn rhs(&mut self, r: usize, v: f64) { if r != 0 { self.put(r, self.n, v); } }
    fn diff(&mut self, r: usize, p: usize, m: usize, g: f64) { self.coef(r, p, g); self.coef(r, m, -g); }
    fn conduct(&mut self, p: usize, m: usize, g: f64) { self.diff(p, p, m, g); self.diff(m, p, m, -g); }
    fn branch(&mut self, p: usize, m: usize, b: usize) {
        self.coef(p, b, 1.0); self.coef(m, b, -1.0); self.diff(b, p, m, 1.0);
    }
    fn complex(&mut self, r: usize, c: usize, re: f64, im: f64) {
        if r != 0 && c != 0 {
            self.put(2*r, 2*c, re); self.put(2*r+1, 2*c+1, re);
            self.put(2*r, 2*c+1, -im); self.put(2*r+1, 2*c, im);
        }
    }
    fn ac_branch(&mut self, p: usize, m: usize, b: usize, z: f64) {
        self.complex(p,b,1.0,0.0); self.complex(m,b,-1.0,0.0);
        self.complex(b,p,1.0,0.0); self.complex(b,m,-1.0,0.0); self.complex(b,b,0.0,-z);
    }
    fn solve(mut self) -> Vec<f64> {
        let a = &mut self.a;
        let s = self.n + 1;
        for k in 0..self.n {
            let mut p = k;
            for j in k+1..self.n { if a[j*s+k].abs() > a[p*s+k].abs() { p = j; } }
            assert!(a[p*s+k].is_finite() && a[p*s+k] != 0.0);
            if p != k { for j in k..s { a.swap(k*s+j,p*s+j); } }
            let (rows, tail) = a.split_at_mut((k+1)*s);
            let pivot = &rows[k*s..(k+1)*s];
            for row in tail.chunks_exact_mut(s) {
                if row[k] == 0.0 { continue; }
                let t = row[k]/pivot[k];
                for (r,p) in row[k+1..].iter_mut().zip(&pivot[k+1..]) { *r -= t*p; }
            }
        }
        let mut x = vec![0.0; self.n];
        for i in (0..self.n).rev() {
            let mut q = a[i*s+self.n];
            for j in i+1..self.n { q -= a[i*s+j]*x[j]; }
            x[i] = q/a[i*s+i];
            assert!(x[i].is_finite());
        }
        x
    }
}
fn mesh() -> i64 {
    let mut h=0;
    for _ in 0..20 {
        let mut a=System::new(256);
        a.put(0,0,1.0);
        let mut b=226;
        for y in 0..15 { for k in 0..15 {
            let p=1+y*15+k;
            if k==0 || k==14 { a.branch(p,0,b); a.rhs(b,if k==14 {1.0} else {0.0}); b+=1; }
            if k>0 { a.conduct(p,p-1,0.001); }
            if y>0 { a.conduct(p,p-15,0.001); }
        }}
        for v in &a.solve()[1..226] { h=fold(h,*v); }
    }
    h
}
fn bridge() -> i64 {
    let mut x=[0.0;9];
    let (mut h, mut last, mut old_i)=(0,0.0,0.0);
    for step in 1..=400 {
        let now=if step==400 {0.01} else {step as f64*0.000025};
        let (g,v0,src)=(2e-5/(now-last),x[2]-x[3],3.0*(TAU*100.0*now).sin());
        for iter in 0..80 {
            let mut a=System::new(9);
            a.put(0,0,1.0); a.branch(1,0,4); a.rhs(1,-x[4]); a.rhs(4,src-x[1]);
            for (p,m,b) in [(1,2,5),(0,2,6),(3,1,7),(3,0,8)] {
                let z=(x[p]-x[m])/0.025852;
                a.coef(p,b,1.0); a.coef(m,b,-1.0); a.rhs(p,-x[b]); a.rhs(m,x[b]);
                a.diff(b,p,m,-1e-12*z.exp()/0.025852); a.coef(b,b,1.0);
                a.rhs(b,1e-12*z.exp_m1()-x[b]);
            }
            let v=x[2]-x[3];
            let cur=0.001*v+g*(v-v0)-old_i;
            a.conduct(2,3,g+0.001); a.conduct(2,0,1e-7); a.conduct(3,0,1e-7);
            a.rhs(2,-cur-1e-7*x[2]); a.rhs(3,cur-1e-7*x[3]);
            let mut delta=0.0_f64;
            for (v,d) in x.iter_mut().zip(a.solve()) { *v+=d; delta=delta.max(d.abs()); }
            if delta<1e-12 { break; }
            assert!(iter<79);
        }
        let v=x[2]-x[3];
        old_i=g*(v-v0)-old_i; last=now; h=fold(h,v);
    }
    h
}
fn ladder() -> i64 {
    let mut h=0;
    for i in 1..=1000 {
        let w=TAU*(100.0*i as f64);
        let mut a=System::new(50);
        a.put(0,0,1.0); a.put(1,1,1.0); a.ac_branch(1,0,13,0.0); a.put(26,50,1.0);
        for j in 1..=12 {
            a.complex(j,j,if j==12 {0.01} else {0.0001},w*1e-8);
            if j>1 { a.ac_branch(j-1,j,12+j,w*0.001); }
        }
        let x=a.solve();
        h=fold(fold(h,x[24]),x[25]);
    }
    h
}
fn main() {
    let h=match std::env::args().nth(1).as_deref() {
        Some("mesh")=>mesh(), Some("bridge")=>bridge(), Some("ladder")=>ladder(), _=>std::process::exit(2),
    };
    println!("CHECK {h}");
}
