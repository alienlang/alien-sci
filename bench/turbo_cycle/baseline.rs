//! Matched scalar cycle, meanline compressor and nozzle map, with native f64/u32 arithmetic.
use std::time::Instant;

const G: f64 = 1.4;
const R: f64 = 287.05;
fn sq(x: f64) -> f64 { x * x }
fn delta(x: f64) -> f64 { (x - 1.0) * (x + 1.0) }

fn fan(i: i32) -> f64 {
    let (pa, ta, fpr, lhv) = (37_000.0, 240.0, 1.52_f64, 43_000_000.0);
    let mach = 0.55 + f64::from(i * 37 % 997) * 0.0003;
    let opr = 24.0 + f64::from(i * 73 % 991) * 0.012;
    let bpr = 5.0 + f64::from(i * 107 % 983) * 0.006;
    let t4 = 1550.0 + f64::from(i * 151 % 977) * 0.25;
    let a = (G - 1.0) / G;
    let cp = R / a;
    let v0 = mach * (G * (R * ta)).sqrt();
    let th = 1.0 + 0.5 * (G - 1.0) * sq(mach);
    let (t2, p2) = (ta * th, 0.99 * th.powf(1.0 / a));
    let (t13, p13) = (t2 * fpr.powf(a / 0.91), p2 * fpr);
    let (t3, p3) = (t13 * (opr / fpr).powf(a / 0.90), p2 * opr);
    let p4 = p3 * 0.95;
    let (wc, wf) = (cp * (t3 - t13), cp * (t13 - t2));
    let f = cp * (t4 - t3) / (lhv - cp * t4);
    let wt = (wc + (1.0 + bpr) * wf) / (1.0 + f);
    let t5 = t4 - wt / cp;
    let p5 = p4 * (t5 / t4).powf(1.0 / (a * 0.92));
    let (j9, j19) = (cp * (t5 * (1.0 - p5.powf(-a))), cp * (t13 * (1.0 - p13.powf(-a))));
    let (v9, v19) = ((2.0 * j9).sqrt(), (2.0 * j19).sqrt());
    let (t9, t19) = (t5 - j9 / cp, t13 - j19 / cp);
    let force = ((1.0 + f) * v9 + bpr * v19) - (1.0 + bpr) * v0;
    let (heat, useful) = (f * lhv, force * v0);
    let jet = useful + 0.5 * ((1.0 + f) * sq(v9 - v0) + bpr * sq(v19 - v0));
    let (tsfc, eth, ep, eo) = (f / force, jet / heat, useful / jet, useful / heat);
    assert!(force.is_finite() && force > 0.0 && eth > 0.0 && ep > 0.0 && eo > 0.0);
    force + 1e6 * tsfc + 100.0 * f + 100.0 * (eth + ep + eo)
        + (t2 + t3 + t4 + t5 + t13 + t9 + t19) / 32.0
        + (pa * p2 + pa * p3 + pa * p4 + pa * p5 + pa * p13) / 1e5
        + (v0 + v9 + v19) / 16.0 + (wc + wf + wt) / 1e3
}

fn stage(i: i32) -> f64 {
    let t00 = 290.0;
    let u = 220.0 + f64::from(i * 13 % 997) * 0.04;
    let cx = 158.0 + f64::from(i * 11 % 997) * 0.026;
    let (ct1, ct2) = (0.28 * u, 0.72 * u);
    let (turn, cx2) = (ct2 - ct1, sq(cx));
    let work = u * turn;
    let (w1, w2) = ((cx2 + sq(ct1 - u)).sqrt(), (cx2 + sq(ct2 - u)).sqrt());
    let (ke1, ke2) = (0.5 * (cx2 + sq(ct1)), 0.5 * (cx2 + sq(ct2)));
    let df = (1.0 - w2 / w1) + 0.5 * ((turn / w1) / 1.2);
    let e = G / (G - 1.0);
    let (cp, gr) = (e * R, G * R);
    let dt = work / cp;
    let (mut p, mut t0, mut rows) = (1.0, t00, [[0.0; 4]; 12]);
    for (j, v) in rows.iter_mut().enumerate() {
        let t = t00 + (j + 1) as f64 * dt;
        let pi = (1.0 + dt / t0).powf(e * 0.91);
        *v = [t, pi, w1 / (gr * (t0 - ke1 / cp)).sqrt(), w2 / (gr * (t - ke2 / cp)).sqrt()];
        assert!(t > 0.0 && pi.is_finite() && v[2].is_finite() && v[3].is_finite());
        p *= pi;
        t0 = t;
    }
    let frac = 12.0 * dt / t00;
    let x = ((G - 1.0) / G) * p.ln();
    let dis = if x.abs() < 0.0001 { exp_one(x) } else { x.exp() - 1.0 };
    let acc: f64 = rows.iter().map(|v| v[0] / 64.0 + 8.0 * v[1] + v[2] + v[3]).sum();
    acc + 12.0 * work / 1e3 + 4.0 * p + 64.0 * (dis / frac) + 32.0 * df
}

fn log_one(x: f64) -> f64 {
    let u = 1.0 + x;
    if u == 1.0 { x } else { u.ln() - ((u - 1.0) - x) / u }
}
fn exp_one(x: f64) -> f64 {
    if x < 0.0001 { x * (1.0 + x * (0.5 + x * (1.0/6.0 + x/24.0))) } else { x.exp() - 1.0 }
}
fn theta(m: f64) -> f64 { 1.0 + 0.5 * (G - 1.0) * sq(m) }
fn pressure(m: f64) -> f64 { (-G * (log_one((G - 1.0) * (0.5 * sq(m))) / (G - 1.0))).exp() }
fn sonic() -> f64 { pressure(1.0) * theta(1.0).sqrt() }
fn log_area(m: f64) -> f64 {
    let (d, k) = (delta(m), (G - 1.0) / (G + 1.0));
    if d.abs() >= 0.125 { return 0.5 * (log_one(k * d) / k) - m.ln(); }
    let (mut sum, mut kp, mut term) = (0.0, k, sq(d));
    for n in 2..=18 {
        sum += term * ((1.0 - kp) / f64::from(n));
        kp *= k;
        term *= -d;
    }
    0.5 * sum
}
fn invert(target: f64, sup: bool, sf: f64) -> f64 {
    if target <= 0.0 { return 1.0; }
    let step = (target * (0.5 * (G + 1.0))).sqrt();
    let (mut lo, mut hi) = if sup { (1.0, 10_000.0) } else { (1e-12, 1.0) };
    let mut m = if sup { 1.0 + step } else if step < 0.4 { 1.0 - step } else { (sf * (-target).exp()).max(lo) };
    for j in (0..=80).rev() {
        let err = log_area(m) - target;
        let y = m - (err * m * theta(m)) / delta(m);
        if if sup { err < 0.0 } else { err > 0.0 } { lo = m; } else { hi = m; }
        let mid = lo + 0.5 * (hi - lo);
        if j == 0 || err == 0.0 || m == y || mid == lo || mid == hi { break; }
        m = if y > lo && y < hi { y } else { mid };
    }
    m
}
fn shock_log(m: f64) -> f64 {
    let (d, a) = (delta(m), 0.5 * (G - 1.0));
    let k = a / (1.0 + a);
    let b = 1.0 + k;
    if d < 0.1 {
        let (mut sum, mut kp, mut v, mut powers, mut term) = (0.0, sq(k), sq(b), 1.0 + b + sq(b), d * sq(d));
        for n in 3..=18 {
            let c = 1.0 - 0.5 * ((1.0 + k) * kp + (1.0 - k) * powers);
            sum += term * (c / f64::from(n));
            v *= 1.0 + k;
            kp *= k;
            powers += v;
            term *= -d;
        }
        return sum;
    }
    let v = sq(m);
    let dm2 = (-d) * (1.0 + G * v) / (G * v - a);
    log_one(b * d) + (G / (G - 1.0)) * log_one((a * dm2) / theta(m))
}
fn shock_root(mut hi: f64, goal: f64) -> f64 {
    let mut lo = 1.0;
    for j in (0..=60).rev() {
        let m = lo + 0.5 * (hi - lo);
        if j == 0 || m == lo || m == hi { return m; }
        let z = shock_log(m);
        let d = ((m - 1.0) / m) * (m + 1.0);
        let slope = (-2.0 * G) * sq(d) / ((theta(m) / m) * (2.0 * G * sq(m) - (G - 1.0)));
        let cand = m - (z - goal) / slope;
        if z > goal { lo = m; } else { hi = m; }
        if z == goal { return m; }
        if cand > lo && cand < hi {
            let y = shock_log(cand);
            if y == goal || sq(y - goal) < 2.5e-31 { return cand; }
            if y > goal { lo = cand; } else { hi = cand; }
        }
    }
    unreachable!()
}
fn nozzle(i: i32) -> f64 {
    let (tf, area): (f64, f64) = (450.0, 0.8);
    let ar = 1.0 + f64::from(i * 91 % 4093) * 0.0015;
    let pb = 0.025 + f64::from(i * 157 % 4091) * 0.000236;
    let sc = area * (G.sqrt() / (R.sqrt() * tf.sqrt()));
    let sf = sonic();
    let la = ar.ln();
    let onset = pressure(invert(la, false, sf));
    let (mut pe, mut flow, mut total, mut mt, mut ms, mut area_s) = (pb, sc * sf, 1.0, 1.0, 0.0, 0.0);
    let (kind, mut me);
    if pb >= onset {
        kind = 1.0;
        me = (2.0 * (exp_one((-(G - 1.0) / G) * pb.ln()) / (G - 1.0))).sqrt();
        if pb != onset { mt = invert(log_area(me) - la, false, sf); flow = sc * ((ar * pb) * (me * theta(me).sqrt())); }
    } else {
        me = invert(la, true, sf);
        pe = pressure(me);
        let shock_exit = pe * (1.0 + (2.0 * G / (G + 1.0)) * delta(me));
        if pb >= shock_exit {
            kind = 2.0;
            let x2 = sq((sf / ar) / pb);
            let mex = ((2.0 * x2) / (1.0 + (1.0 + 2.0 * (G - 1.0) * x2).sqrt())).sqrt();
            let pp = pressure(mex);
            ms = shock_root(me, (pb / pp).ln());
            total = shock_log(ms).exp();
            area_s = log_area(ms).exp();
            (me, pe) = (mex, total * pp);
        } else { kind = if pb > pe { 3.0 } else if pb < pe { 5.0 } else { 4.0 }; }
    }
    let te = tf / theta(me);
    assert!(pe > 0.0 && mt > 0.0 && me > 0.0 && te > 0.0 && flow.is_finite());
    kind + 2.0 * mt + 4.0 * me + 8.0 * pe + te / 64.0 + 100.0 * flow + area_s / 8.0 + 4.0 * ms + 16.0 * total
}
fn sweep(kernel: fn(i32) -> f64, count: i32) -> u32 {
    (0..count).fold(1_u32, |h, i| h.wrapping_mul(1_664_525).wrapping_add((1000.0 * kernel(i) + 0.5) as u32))
}
fn main() {
    assert_ne!(sweep(fan, 512) ^ sweep(stage, 512) ^ sweep(nozzle, 512), 0);
    let t = Instant::now(); let f = sweep(fan, 25_000); let a = t.elapsed().as_secs_f64() * 1e3;
    let t = Instant::now(); let s = sweep(stage, 5_000); let b = t.elapsed().as_secs_f64() * 1e3;
    let t = Instant::now(); let n = sweep(nozzle, 20_000); let c = t.elapsed().as_secs_f64() * 1e3;
    println!("{a:.9} {f} {b:.9} {s} {c:.9} {n}");
}
