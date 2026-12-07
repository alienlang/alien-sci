//! Scalar Rust baseline for the matched NASA-7 and HP workloads.
use std::{env, fs, time::Instant};

type Data = [[f64; 17]; 12];
const R: f64 = 8.31446261815324;
const P0: f64 = 101325.0;

#[derive(Clone, Copy)]
struct Feed { c: f64, h: f64, o: f64, n: f64, p: f64, energy: f64 }
struct State { y: [f64; 12], oxygen: f64, derivative: f64 }

fn poly(t: f64, a: f64, b: f64, c: f64, d: f64, e: f64) -> f64 {
    a+t*(b+t*(c+t*(d+t*e)))
}
fn hr(a: &[f64], t: f64) -> f64 {
    a[5]+t*poly(t,a[0],a[1]*0.5,a[2]/3.0,a[3]*0.25,a[4]*0.2)
}
fn sr(a: &[f64], t: f64, lt: f64) -> f64 {
    poly(t,a[6]+a[0]*lt,a[1],a[2]*0.5,a[3]/3.0,a[4]*0.25)
}
fn cp(a: &[f64], t: f64) -> f64 { poly(t,a[0],a[1],a[2],a[3],a[4]) }

fn aggregate(data: &Data, x: &[f64; 12], sum: f64, off: usize) -> [f64; 7] {
    let mut a = [0.0; 7];
    for k in 0..7 {
        let mut z = 0.0;
        for i in 0..12 { z += x[i]*data[i][off+k]; }
        a[k] = z/sum;
    }
    a
}
fn hinv(a: &[f64], goal: f64, mut lo: f64, mut hi: f64) -> f64 {
    let (l,h) = (R*hr(a,lo),R*hr(a,hi));
    if goal < l || goal > h { return -1.0 }
    if goal == l { return lo }
    if goal == h { return hi }
    let mut t = lo+(hi-lo)*((goal-l)/(h-l));
    for i in 0..=64 {
        let f = R*hr(a,t)-goal;
        if f == 0.0 || i == 64 { return t }
        if f < 0.0 { lo = t } else { hi = t }
        let (mid,next) = (0.5*(lo+hi),t-f/(R*cp(a,t)));
        if mid == lo || mid == hi {
            let other = if t == lo { hi } else { lo };
            return if (R*hr(a,other)-goal).abs() < f.abs() { other } else { t };
        }
        t = if lo < next && next < hi { next } else { mid };
    }
    unreachable!()
}
fn mix_one(data: &Data, j: usize) -> i64 {
    let t = 300.0+(j%257) as f64*(4699.0/256.0);
    let p = (100000+(j%9)*20000) as f64;
    let mut x = [0.0; 12];
    let mut total = 0.0;
    for i in 0..12 {
        x[i] = (if i == j%12 {1.73} else if i == (j+1)%12 {0.0} else {0.125})/1.73;
        total += x[i];
    }
    let a = aggregate(data,&x,total,if t > 1000.0 {10} else {3});
    let (c,h,u) = (cp(&a,t),R*hr(&a,t),R*(hr(&a,t)-t));
    let gamma = c/(c-1.0);
    let (mut mass,mut mix) = (0.0,0.0);
    for i in 0..12 {
        let y = x[i]/total;
        if y > 0.0 { mix -= y*y.ln(); }
        mass += x[i]*data[i][2];
    }
    mass /= total;
    let entropy = R*(sr(&a,t,t.ln())+(mix-(p.ln()-11.52608845149651)));
    let sound = ((R*(gamma*t))/mass).sqrt();
    let mut back = hinv(&aggregate(data,&x,total,3),h,200.0,1000.0);
    if back < 0.0 { back = hinv(&aggregate(data,&x,total,10),h,1000.0000000000001,5000.0); }
    assert!(back >= 0.0, "energy outside NASA inverse");
    (0.5+1000.0*(back+sound+R*c+0.1*entropy+0.0001*(h+u)+10.0*gamma+100.0*mass)) as i64
}

fn positive(a: f64, b: f64, c: f64) -> f64 {
    2.0*c/(b+(b*b+4.0*(a*c)).sqrt())
}
fn at_oxygen(f: Feed, g: &[f64; 12], x: f64, q: f64, factor: f64) -> State {
    let (base,half) = (0.5*g[1],0.5*g[0]);
    let z = x+(base+(g[4]-g[5]));
    let cr = (-z.abs()).exp();
    let ratio = if z > 0.0 {cr/factor} else {factor*cr};
    let big = f.c/(1.0+ratio);
    let small = ratio*big;
    let (co,co2) = if z > 0.0 {(small,big)} else {(big,small)};
    let rw = factor*(x+(base+(g[0]-g[3]))).exp();
    let rh = (half-g[9]).exp();
    let roh = factor*(x+(base+(half-g[8]))).exp();
    let hy = positive(2.0*(1.0+rw),rh+roh,q*f.h);
    let h2 = hy*hy/q;
    let (w,h,oh) = (rw*h2,rh*(hy/q),roh*(hy/q));
    let hd = (4.0*h2*(w+oh)+(w*(h+oh)+h*oh))/(4.0*(h2+w)+(h+oh));
    let rn = factor*(x+(base+(0.5*g[2]-g[11]))).exp();
    let ny = positive(2.0,rn,q*f.n);
    let (n2,no) = (ny*ny/q,rn*(ny/q));
    let nd = (4.0*n2/(4.0*n2+no))*no;
    let (o2,o) = ((factor*factor)*(2.0*x).exp()/q,factor*(x+(base-g[10])).exp()/q);
    let cd = if f.c > 0.0 {(co/f.c)*co2} else {0.0};
    State {y: [h2,o2,n2,w,co,co2,0.0,0.0,oh,h,o,no],
        oxygen:(2.0*o2+o)+((co+2.0*co2)+((w+oh)+no)), derivative:((4.0*o2+o)+cd)+(hd+nd)}
}
fn oxygen_root(f: Feed, g: &[f64; 12], q: f64) -> [f64; 12] {
    let top = 0.5*(0.5*(q*f.o)).ln();
    let (mut lo,mut hi,mut x,mut factor,mut refine) = (top-300.0,top+0.001,top-3.0,1.0,false);
    for _ in 0..96 {
        let s = at_oxygen(f,g,x,q,factor);
        let residual = s.oxygen-f.o;
        if residual.abs() < 1.2e-15*f.o { return s.y }
        let delta = residual/s.derivative;
        if residual < 0.0 { lo = x } else { hi = x }
        let (mid,trial) = (0.5*(lo+hi),x-delta);
        if mid == lo || mid == hi || refine {
            assert!(delta.abs() < 1e-8, "oxygen balance below resolution");
            refine = true;
            factor *= (-delta).exp();
        } else { x = if lo < trial && trial < hi { trial } else { mid }; }
    }
    panic!("oxygen balance did not converge")
}
fn thermal(data: &Data, f: Feed, t: f64) -> (f64,[f64; 12]) {
    let (mut h,mut g,lt) = ([0.0;12],[0.0;12],t.ln());
    for i in 0..12 {
        let a = &data[i][if t > 1000.0 {10} else {3}..];
        h[i] = hr(a,t);
        g[i] = h[i]/t-sr(a,t,lt);
    }
    let mut q = f.p/(f.c+0.5*(f.o+(f.h+f.n)));
    for _ in 0..96 {
        let y = oxygen_root(f,&g,q);
        let mut n = 0.0;
        for item in y { n += item; }
        let next = f.p/n;
        if (q-next).abs() < 2e-15*next {
            let mut total = 0.0;
            for i in 0..12 { total += h[i]*y[i]; }
            return (total-f.energy,y)
        }
        q = next;
    }
    panic!("pressure balance did not converge")
}
fn flame_one(data: &Data, i: usize) -> i64 {
    let (fuel,c,h) = [(6,1.0,4.0),(0,0.0,2.0),(7,3.0,8.0)][i%3];
    let (t0,p) = (298.15+0.9375*(i%129) as f64,(100000+1250*(i%121)) as f64/P0);
    let phi = 0.70+(i%111) as f64*0.005;
    let o2 = (c+0.25*h)/phi;
    let n2 = o2*3.76;
    let initial = (o2*hr(&data[1][3..],t0)+n2*hr(&data[2][3..],t0))+hr(&data[fuel][3..],t0);
    let f = Feed {c,h,o:2.0*o2,n:2.0*n2,p,energy:initial};
    let (mut lo,mut hi,mut prev) = (t0,3500.0,0);
    let (mut fl,mut fh) = (thermal(data,f,lo).0,thermal(data,f,hi).0);
    let tol = 4e-14*initial.abs().max(p/(p/((1.0+(o2+n2))*t0)));
    for _ in 0..96 {
        let guess = lo+(hi-lo)*(fl/(fl-fh));
        let t = if lo < guess && guess < hi { guess } else { 0.5*(lo+hi) };
        let (residual,y) = thermal(data,f,t);
        if residual.abs() < tol {
            let mut checksum = t;
            for k in 0..12 { checksum += (k+1) as f64*y[k]; }
            return (0.5+1000.0*checksum) as i64
        }
        if residual < 0.0 { lo = t; fl = residual; if prev == -1 { fh *= 0.5 } prev = -1; }
        else { hi = t; fh = residual; if prev == 1 { fl *= 0.5 } prev = 1; }
    }
    panic!("thermal balance did not converge")
}

fn main() {
    let raw = fs::read_to_string(env::args_os().nth(1).expect("coefficient path")).unwrap();
    let mut data = [[0.0;17];12];
    let mut fields = raw.split_whitespace();
    for row in &mut data { for item in row { *item = fields.next().unwrap().parse().unwrap(); } }
    assert!(fields.next().is_none());
    let mut warm = 0;
    for i in 0..500 { warm += mix_one(&data,i); warm += flame_one(&data,i); }
    std::hint::black_box(warm);
    let begin = Instant::now();
    let m: i64 = (0..25000).map(|i| mix_one(&data,i)).sum();
    let mix_ns = begin.elapsed().as_nanos();
    let begin = Instant::now();
    let f: i64 = (0..2000).map(|i| flame_one(&data,i)).sum();
    println!("{} {} {m} {f}",mix_ns,begin.elapsed().as_nanos());
}
