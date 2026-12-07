use std::{env, hint::black_box, time::Instant};

fn quant(x: f64) -> i64 { (x * 10000. + 0.5).floor() as i64 }

fn pk() -> i64 {
    let mut sum = 0;
    for i in 0..2000 {
        let v1 = 6. + 0.05 * (i % 31) as f64;
        let v2 = 12. + 0.1 * (i % 37) as f64;
        let cl = 0.9 + 0.025 * (i % 19) as f64;
        let q = 1.6 + 0.03 * (i % 23) as f64;
        let (k, u, v) = (cl / v1, q / v1, q / v2);
        let scale = k.max(u.max(v));
        let (x, u, v) = (k/scale, u/scale, v/scale);
        let y = x + u - v;
        let r = u.sqrt()*v.sqrt();
        let d2 = 2.*r;
        let gap = (y*y + d2*d2).sqrt();
        let ar = 0.5*(x+u+v+gap);
        let (a, b) = (scale*ar, k*(v/ar));
        let small = (d2/gap)*(r/(gap+y.abs()));
        let (w, w2) = if y < 0. { (small, 1.-small) } else { (1.-small, small) };
        for j in 0..64 {
            let mut c = 0.;
            for (z, dose) in [10., 12., 9., 11.].into_iter().enumerate().take(j/16 + 1) {
                let t = 0.25 * j as f64 - 4. * z as f64;
                c += dose / v1 * (w * (-a*t).exp() + w2 * (-b*t).exp());
            }
            let above = c >= 0.7;
            let ratio = if above { 0.7/c } else { c/0.7 };
            let e = ratio*ratio;
            let pd = if above { 1./(1.+e) } else { e/(1.+e) };
            sum += quant(c + pd);
        }
    }
    sum
}

fn flow(j: usize) -> f64 {
    0.07 + (if j < 128 { j } else if j < 256 { 256-j } else { 0 }) as f64 / 128.
}

fn wind() -> i64 {
    let dt = 1.0/512.;
    let mut sum = 0;
    for i in 0..500 {
        let rd = 1.8 + 0.002*(i%65) as f64;
        let c = 0.75 + 0.005*(i%57) as f64;
        let rp = 0.15 + 0.002*(i%17) as f64;
        let d = (-(dt/c)/rd).exp_m1();
        let mut p = 0.;
        for j in 0..512 { p += d*(p-rd*flow(j)); }
        p /= -(-(1./c)/rd).exp_m1();
        let (mut avg, mut carry) = (0., 0.);
        for j in 0..512 {
            let q = flow(j);
            let add = q/512.-carry;
            let next = avg+add;
            carry = (next-avg)-add;
            avg = next;
            sum += quant(p+rp*q);
            p += d*(p-rd*q);
        }
        sum += quant(p+rp*flow(0)) + quant((rp+rd)*avg);
    }
    sum
}

fn trap(x: f64) -> f64 { if x == 0. { 1. } else { x / -(-x).exp_m1() } }
fn gate(x: f64, a: f64, b: f64) -> f64 {
    let k = a+b;
    x-(-0.005*k).exp_m1()*(a/k-x)
}

#[derive(Clone, Copy)]
struct State { v: f64, m: f64, h: f64, n: f64 }

fn half(s: &mut State) {
    let v = s.v;
    s.m = gate(s.m, trap(0.1*(v+40.)), 4.*((-65.-v)/18.).exp());
    s.h = gate(s.h, 0.07*(0.05*(-65.-v)).exp(), 1./(1.+(0.1*(-35.-v)).exp()));
    s.n = gate(s.n, 0.1*trap(0.1*(v+55.)), 0.125*(0.0125*(-65.-v)).exp());
}

fn hh() -> i64 {
    let mut sum = 0;
    for i in 0..40 {
        let mut s = State {v:-64.99637933119206, m:0.052955086813008125, h:0.5959941247398638, n:0.31773239976086576};
        sum += quant(s.v+100.);
        for _ in 0..4000 {
            let v = s.v;
            half(&mut s);
            let na = 120.*s.h*(s.m*(s.m*s.m));
            let n2 = s.n*s.n;
            let k = 36.*n2*n2;
            let ion = na*(v-50.)+k*(v+77.)+0.3*(v+54.387);
            s.v += (0.5*i as f64-ion)/(100.+0.5*(na+k+0.3));
            half(&mut s);
            sum += quant(s.v+100.) + if v < 0. && s.v >= 0. { 10000000 } else { 0 };
        }
    }
    sum
}

fn main() {
    let args: Vec<_> = env::args().collect();
    assert_eq!(args.len(), 4);
    let job = args[1].as_str();
    let f: fn() -> i64 = match job { "pk" => pk, "wind" => wind, "hh" => hh, _ => panic!("unknown workload") };
    let reps: u32 = args[2].parse().unwrap();
    let warm: u32 = args[3].parse().unwrap();
    assert!(reps > 0);
    for _ in 0..warm { black_box(f()); }
    let start = Instant::now();
    let mut sum = 0;
    for _ in 0..reps { sum = black_box(f()); }
    println!("WORKLOAD {job} MS {:.9} CHECKSUM {sum}", start.elapsed().as_secs_f64()*1000./f64::from(reps));
}
