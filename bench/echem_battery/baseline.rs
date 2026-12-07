// Binary64 reference kernels for the matched electrochemistry benchmark.
#![allow(unused_parens, unused_mut)]
use std::time::Instant;

fn quant(mut h: i64, mut i: i64, mut x: f64) -> i64 {
    return ((h + ((1 + (i % 1021)) * (f64::floor(((x * 100000.0) + 0.5)) as i64))) & 4294967295);
}

fn checksum(mut h: i64, data: &[f64], mut n: i64) -> i64 {
    for i in 0..n {
        h = quant(h, i, data[(i as usize)]);
    }
    return h;
}

fn objective(x: &[f64], freq: &[f64], obs: &[f64], mut n: i64, residual: &mut [f64], jac: &mut [f64]) -> f64 {
    // Five-coordinate analytic Randles Jacobian and modulus-weighted residuals.
    let mut rs: f64 = f64::exp(x[0]);
    let mut rct: f64 = f64::exp(x[1]);
    let mut q: f64 = f64::exp(x[2]);
    let mut alpha: f64 = x[3];
    let mut aw: f64 = f64::exp(x[4]);
    let mut ca: f64 = f64::cos((1.5707963267948966 * alpha));
    let mut sa: f64 = f64::sin((1.5707963267948966 * alpha));
    let mut cost: f64 = 0.0;
    for i in 0..n {
        let mut w: f64 = (6.283185307179586 * freq[(i as usize)]);
        let mut lw: f64 = f64::ln(w);
        let mut yp: f64 = (q * f64::exp((alpha * lw)));
        let mut yr: f64 = (yp * ca);
        let mut yi: f64 = (yp * sa);
        let mut wr: f64 = ((0.7071067811865476 * aw) / f64::sqrt(w));
        let mut wi: f64 = -(wr);
        let mut fr: f64 = (rct + wr);
        let mut fi: f64 = wi;
        let mut dr: f64 = (1.0 + ((yr * fr) - (yi * fi)));
        let mut di: f64 = ((yr * fi) + (yi * fr));
        let mut k: f64 = f64::max(f64::abs(dr), f64::abs(di));
        let mut u: f64 = (dr / k);
        let mut v: f64 = (di / k);
        let mut ds: f64 = ((u * u) + (v * v));
        let mut ir: f64 = ((u / k) / ds);
        let mut ii: f64 = (-((v / k)) / ds);
        let mut zr: f64 = ((fr * ir) - (fi * ii));
        let mut zi: f64 = ((fr * ii) + (fi * ir));
        let mut ur: f64 = ((ir * ir) - (ii * ii));
        let mut ui: f64 = ((ir * ii) + (ii * ir));
        let mut qr: f64 = ((zr * zr) - (zi * zi));
        let mut qi: f64 = ((zr * zi) + (zi * zr));
        let mut cr: f64 = -(((qr * yr) - (qi * yi)));
        let mut ci: f64 = -(((qr * yi) + (qi * yr)));
        let mut ar: f64 = ((cr * lw) - (ci * 1.5707963267948966));
        let mut ai: f64 = ((cr * 1.5707963267948966) + (ci * lw));
        let mut er: f64 = ((ur * wr) - (ui * wi));
        let mut ei: f64 = ((ur * wi) + (ui * wr));
        let mut j: i64 = (2 * i);
        let mut m: f64 = f64::max(1e-100, f64::max(f64::abs(obs[(j as usize)]), f64::abs(obs[((j + 1) as usize)])));
        let mut orr: f64 = (obs[(j as usize)] / m);
        let mut oii: f64 = (obs[((j + 1) as usize)] / m);
        let mut weight: f64 = ((1.0 / m) / f64::max(1.0, f64::sqrt(((orr * orr) + (oii * oii)))));
        let mut xr: f64 = (weight * ((rs + zr) - obs[(j as usize)]));
        let mut xi: f64 = (weight * (zi - obs[((j + 1) as usize)]));
        residual[(j as usize)] = xr;
        residual[((j + 1) as usize)] = xi;
        cost += ((xr * xr) + (xi * xi));
        let mut off: i64 = (10 * i);
        jac[(off as usize)] = (weight * rs);
        jac[((off + 1) as usize)] = (weight * (rct * ur));
        jac[((off + 2) as usize)] = (weight * cr);
        jac[((off + 3) as usize)] = (weight * ar);
        jac[((off + 4) as usize)] = (weight * er);
        jac[((off + 5) as usize)] = 0.0;
        jac[((off + 6) as usize)] = (weight * (rct * ui));
        jac[((off + 7) as usize)] = (weight * ci);
        jac[((off + 8) as usize)] = (weight * ai);
        jac[((off + 9) as usize)] = (weight * ei);
    }
    return cost;
}

fn gram(jac: &[f64], residual: &[f64], mut rows: i64, a: &mut [f64], g: &mut [f64]) -> () {
    // Compute J'J and J'r using the same row order as the production solver.
    for i in 0..5 {
        let mut gs: f64 = 0.0;
        for k in 0..rows {
            gs += (jac[(((5 * k) + i) as usize)] * residual[(k as usize)]);
        }
        g[(i as usize)] = gs;
        for j in i..5 {
            let mut s: f64 = 0.0;
            for k in 0..rows {
                s += (jac[(((5 * k) + i) as usize)] * jac[(((5 * k) + j) as usize)]);
            }
            a[(((5 * i) + j) as usize)] = s;
            a[(((5 * j) + i) as usize)] = s;
        }
    }
}

fn damped_step(a: &[f64], g: &[f64], mut mu: f64, out: &mut [f64]) -> bool {
    // Solves the damped five-dimensional normal equations by Cholesky.
    let mut l = vec![0.0; 25 as usize];
    for i in 0..5 {
        for j in 0..(i + 1) {
            let mut s: f64 = 0.0;
            for k in 0..j {
                s += (l[(((5 * i) + k) as usize)] * l[(((5 * j) + k) as usize)]);
            }
            let mut d: f64 = a[(((5 * i) + j) as usize)];
            if ((i == j)) {
                d += (mu * (if (d > 0.0) { d } else { 1.0 }));
                if ((d <= s)) {
                    return false;
                }
                l[(((5 * i) + j) as usize)] = f64::sqrt((d - s));
            } else {
                l[(((5 * i) + j) as usize)] = ((d - s) / l[(((5 * j) + j) as usize)]);
            }
        }
    }
    for i in 0..5 {
        let mut s: f64 = 0.0;
        for j in 0..i {
            s += (l[(((5 * i) + j) as usize)] * out[(j as usize)]);
        }
        out[(i as usize)] = ((-(g[(i as usize)]) - s) / l[(((5 * i) + i) as usize)]);
    }
    for v in 0..5 {
        let mut i: i64 = (4 - v);
        let mut s: f64 = 0.0;
        for j in (i + 1)..5 {
            s += (l[(((5 * j) + i) as usize)] * out[(j as usize)]);
        }
        out[(i as usize)] = ((out[(i as usize)] - s) / l[(((5 * i) + i) as usize)]);
    }
    return true;
}

fn cnls(freq: &[f64], data: &[f64], mut n: i64, p: &mut [f64]) -> () {
    // LM with log-positive parameters, direct alpha, and a decrease-only damping schedule.
    p[0] = f64::ln(1.2);
    p[1] = f64::ln(3.0);
    p[2] = f64::ln(0.05);
    p[3] = 0.71;
    p[4] = f64::ln(0.8);
    let mut residual = vec![0.0; (2 * n) as usize];
    let mut jac = vec![0.0; (10 * n) as usize];
    let mut trial_residual = vec![0.0; (2 * n) as usize];
    let mut trial_jac = vec![0.0; (10 * n) as usize];
    let mut a = vec![0.0; 25 as usize];
    let mut g = vec![0.0; 5 as usize];
    let mut d = vec![0.0; 5 as usize];
    let mut y = vec![0.0; 5 as usize];
    let mut cost: f64 = objective(p, freq, data, n, &mut residual, &mut jac);
    let mut mu: f64 = 0.001;
    let mut refresh: bool = true;
    for _attempt in 0..80 {
        if ((cost < 1e-30)) {
            break;
        }
        if (refresh) {
            gram(&jac, &residual, (2 * n), &mut a, &mut g);
            refresh = false;
        }
        if (!(damped_step(&a, &g, mu, &mut d))) {
            mu *= 10.0;
            continue;
        }
        let mut step: f64 = 0.0;
        let mut valid: bool = true;
        for j in 0..5 {
            step = f64::max(step, f64::abs(d[(j as usize)]));
            y[(j as usize)] = (p[(j as usize)] + d[(j as usize)]);
            if ((j == 3)) {
                valid = (valid && (y[(j as usize)] > 0.0) && (y[(j as usize)] < 1.0));
            } else {
                valid = (valid && (f64::abs(y[(j as usize)]) < 75.0));
            }
        }
        if (!(valid)) {
            mu *= 10.0;
            continue;
        }
        let mut new_cost: f64 = objective(&y, freq, data, n, &mut trial_residual, &mut trial_jac);
        if ((new_cost < cost)) {
            for j in 0..5 {
                p[(j as usize)] = y[(j as usize)];
            }
            if (((new_cost < 1e-30) || (step < 2e-14) || ((step < 1e-09) && ((cost - new_cost) <= (2e-14 * cost))))) {
                break;
            }
            for j in 0..(2 * n) {
                residual[(j as usize)] = trial_residual[(j as usize)];
            }
            for j in 0..(10 * n) {
                jac[(j as usize)] = trial_jac[(j as usize)];
            }
            cost = new_cost;
            mu = f64::max(1e-15, (0.2 * mu));
            refresh = true;
        } else {
            if (((mu < 0.1) && (step < 2e-12))) {
                break;
            }
            mu *= 10.0;
        }
    }
    for i in 0..5 {
        if ((i != 3)) {
            p[(i as usize)] = f64::exp(p[(i as usize)]);
        }
    }
}

fn eis_fixture(freq: &mut [f64], data: &mut [f64], mut n: i64, mut count: i64) -> () {
    // Shared geometric frequency window and independent synthetic Randles spectra.
    for i in 0..n {
        freq[(i as usize)] = f64::exp((-(5.0) + (13.0 * ((i as f64) / ((n - 1) as f64)))));
    }
    for rep in 0..count {
        let mut rs: f64 = (0.8 + (0.002 * (rep as f64)));
        let mut rct: f64 = (4.1 + (0.01 * (rep as f64)));
        let mut q: f64 = (0.032 + (3e-05 * (rep as f64)));
        let mut alpha: f64 = (0.84 - (0.0002 * (rep as f64)));
        let mut aw: f64 = (0.6 + (0.003 * (rep as f64)));
        for i in 0..n {
            let mut w: f64 = (6.283185307179586 * freq[(i as usize)]);
            let mut w0: f64 = ((0.7071067811865476 * aw) / f64::sqrt(w));
            let mut angle: f64 = (1.5707963267948966 * alpha);
            let mut yp: f64 = (q * f64::exp((alpha * f64::ln(w))));
            let mut yr: f64 = (yp * f64::cos(angle));
            let mut yi: f64 = (yp * f64::sin(angle));
            let mut fr: f64 = (rct + w0);
            let mut fi: f64 = -(w0);
            let mut dr: f64 = (1.0 + ((yr * fr) - (yi * fi)));
            let mut di: f64 = ((yr * fi) + (yi * fr));
            let mut ds: f64 = ((dr * dr) + (di * di));
            let mut j: i64 = (2 * ((rep * n) + i));
            data[(j as usize)] = (rs + (((fr * dr) + (fi * di)) / ds));
            data[((j + 1) as usize)] = (((fi * dr) - (fr * di)) / ds);
        }
    }
}

fn eis(mut count: i64, mut n: i64, freq: &[f64], data: &[f64]) -> i64 {
    let mut h: i64 = 0;
    let mut p = vec![0.0; 5 as usize];
    let mut obs = vec![0.0; (2 * n) as usize];
    for rep in 0..count {
        for i in 0..(2 * n) {
            obs[(i as usize)] = data[((((rep * 2) * n) + i) as usize)];
        }
        cnls(freq, &obs, n, &mut p);
        h = checksum(h, &p, 5);
    }
    return h;
}

fn volume(mut i: i64) -> f64 {
    let mut x: f64 = (i as f64);
    return (1.0 + (3.0 * (x * (x + 1.0))));
}

fn factor(a: &mut [f64], impulse: &mut [f64], mut n: i64, mut dt: f64, mut sign: f64) -> () {
    // Conservative volume weights and a precomputed Thomas factor/flux response.
    let mut rate: f64 = (1e-13 / (1e-05 * 1e-05));
    let mut x: f64 = (n as f64);
    let mut k: f64 = (1.5 * ((x * x) * (rate * dt)));
    let mut upper: f64 = 0.0;
    for i in 0..n {
        let mut f: f64 = (i as f64);
        let mut norm: f64 = (k / volume(i));
        let mut l: f64 = (norm * (f * f));
        let mut r: f64 = (if ((i + 1) < n) { (norm * ((f + 1.0) * (f + 1.0))) } else { 0.0 });
        let mut d: f64 = (1.0 / (1.0 + ((l * (1.0 - upper)) + r)));
        upper = (r * d);
        a[((4 * i) as usize)] = l;
        a[(((4 * i) + 1) as usize)] = r;
        a[(((4 * i) + 2) as usize)] = d;
        a[(((4 * i) + 3) as usize)] = upper;
    }
    let mut rhs: f64 = (((sign / 18000.0) * dt) * ((x * (x * x)) / volume((n - 1))));
    impulse[((n - 1) as usize)] = (rhs * a[(((4 * (n - 1)) + 2) as usize)]);
    for t in 0..(n - 1) {
        let mut i: i64 = ((n - 2) - t);
        impulse[(i as usize)] = (impulse[((i + 1) as usize)] * a[(((4 * i) + 3) as usize)]);
    }
}

fn solve_shells(a: &[f64], impulse: &[f64], x: &mut [f64], d: &mut [f64], mut n: i64, mut current: f64) -> f64 {
    // Advances the zero-flux system, adds the affine flux response, and returns volume average.
    let mut prev: f64 = 0.0;
    for i in 0..n {
        let mut y: f64 = x[(i as usize)];
        let mut l: f64 = (if (i > 0) { x[((i - 1) as usize)] } else { y });
        let mut r: f64 = (if ((i + 1) < n) { x[((i + 1) as usize)] } else { y });
        let mut b: f64 = (y + ((a[((4 * i) as usize)] * (l - y)) + (a[(((4 * i) + 1) as usize)] * (r - y))));
        prev = (a[(((4 * i) + 2) as usize)] * (b + (a[((4 * i) as usize)] * prev)));
        d[(i as usize)] = prev;
    }
    prev = 0.0;
    for j in 0..n {
        let mut i: i64 = ((n - 1) - j);
        prev = (d[(i as usize)] + (prev * a[(((4 * i) + 3) as usize)]));
        d[(i as usize)] = prev;
    }
    let mut s: f64 = 0.0;
    for i in 0..n {
        let mut y: f64 = (d[(i as usize)] + (current * impulse[(i as usize)]));
        x[(i as usize)] = y;
        s += (y * volume(i));
    }
    let mut f: f64 = (n as f64);
    return (s / (f * (f * f)));
}

fn moment(mut h: f64, mut x: f64, mut y: f64, mut z: f64, mut d: f64, mut e: f64) -> f64 {
    return ((x + (h * ((-(2.0) * y) + (h * z)))) / (1.0 + (h * ((-(2.0) * d) + (h * e)))));
}

fn spm(mut cells: i64, mut n: i64, mut steps: i64) -> i64 {
    let mut h: i64 = 0;
    let mut hs: f64 = (1.0 / (n as f64));
    let mut m1: f64 = moment(hs, 0.5, 0.3333333333333333, 0.25, 0.5, 0.3333333333333333);
    let mut m2: f64 = moment(hs, 1.5, 2.3333333333333335, 3.75, 1.5, 2.3333333333333335);
    let mut n1: f64 = moment(hs, 0.3333333333333333, 0.25, 0.2, 0.5, 0.3333333333333333);
    let mut n2: f64 = moment(hs, 2.3333333333333335, 3.75, 6.2, 1.5, 2.3333333333333335);
    let mut sb: f64 = (n1 / (n2 - n1));
    let mut sa: f64 = (hs * (m1 - (sb * (m2 - m1))));
    let mut grad: f64 = ((1.0 / 18000.0) / (3.0 * (1e-13 / (1e-05 * 1e-05))));
    let mut dt: f64 = 3.6;
    for rep in 0..cells {
        let mut i: f64 = (1.0 + (0.02 * (rep as f64)));
        let mut ap = vec![0.0; (4 * n) as usize];
        let mut an = vec![0.0; (4 * n) as usize];
        let mut bp = vec![0.0; n as usize];
        let mut bn = vec![0.0; n as usize];
        let mut p = vec![0.0; n as usize];
        let mut q = vec![0.0; n as usize];
        let mut dp = vec![0.0; n as usize];
        let mut dn = vec![0.0; n as usize];
        let mut trace = vec![0.0; (9 * steps) as usize];
        factor(&mut ap, &mut bp, n, dt, 1.0);
        factor(&mut an, &mut bn, n, dt, -(1.0));
        for j in 0..n {
            p[(j as usize)] = 0.2;
            q[(j as usize)] = 0.8;
        }
        let mut temp: f64 = 298.15;
        for j in 0..steps {
            let mut mp: f64 = solve_shells(&ap, &bp, &mut p, &mut dp, n, i);
            let mut mn: f64 = solve_shells(&an, &bn, &mut q, &mut dn, n, i);
            let mut sp: f64 = (p[((n - 1) as usize)] + ((sb * (p[((n - 1) as usize)] - p[((n - 2) as usize)])) + (sa * (i * grad))));
            let mut sn: f64 = (q[((n - 1) as usize)] + ((sb * (q[((n - 1) as usize)] - q[((n - 2) as usize)])) + (sa * (i * -(grad)))));
            let mut yn: f64 = (1.0 - sn);
            let mut up: f64 = (4.35 - (sp * (0.6 + (sp * 0.35))));
            let mut un: f64 = (0.06 + (yn * (0.1 + (0.2 * yn))));
            let mut ocv: f64 = (up - un);
            let mut ip: f64 = (8.0 * (2.0 * f64::sqrt((sp * (1.0 - sp)))));
            let mut inn: f64 = (8.0 * (2.0 * f64::sqrt((sn * (1.0 - sn)))));
            let mut vt: f64 = (8.617333262145179e-05 * temp);
            let mut vp: f64 = (vt * (2.0 * f64::asinh((0.5 * (i / ip)))));
            let mut vn: f64 = (vt * (2.0 * f64::asinh((0.5 * (i / inn)))));
            let mut volt: f64 = (ocv - ((vp + vn) + (i * 0.025)));
            let mut k: f64 = (dt * (1.0 / 170.0));
            let mut b: f64 = (0.5 * (k * 0.25));
            temp += (((k * (i * (ocv - volt))) - ((2.0 * b) * (temp - 298.15))) / (1.0 + b));
            let mut off: i64 = (9 * j);
            trace[(off as usize)] = (((j + 1) as f64) * dt);
            trace[((off + 1) as usize)] = i;
            trace[((off + 2) as usize)] = volt;
            trace[((off + 3) as usize)] = ocv;
            trace[((off + 4) as usize)] = temp;
            trace[((off + 5) as usize)] = sp;
            trace[((off + 6) as usize)] = sn;
            trace[((off + 7) as usize)] = mp;
            trace[((off + 8) as usize)] = mn;
        }
        h = checksum(h, &trace, (9 * steps));
    }
    return h;
}

fn mesh(mut i: i64, mut n: i64, mut end: f64) -> f64 {
    let mut x: f64 = ((i as f64) / (n as f64));
    return (end * (x * (0.075 + (0.925 * x))));
}

fn cv(mut count: i64, mut n: i64, mut half: i64) -> i64 {
    let mut h: i64 = 0;
    let mut span: f64 = 48.0;
    let mut vt: f64 = (8.617333262145179e-05 * 298.15);
    let mut dt: f64 = ((2.0 * span) / (half as f64));
    let mut end: f64 = (18.0 * f64::sqrt(span));
    let mut hh: f64 = mesh(1, n, end);
    let mut xx: f64 = mesh(2, n, end);
    let mut d0: f64 = (xx / (hh * (xx - hh)));
    let mut d1: f64 = (hh / (xx * (xx - hh)));
    let mut far: f64 = (1.0 / (1.0 + f64::exp(span)));
    for rep in 0..count {
        let mut scan: f64 = (0.025 + (0.01 * (rep as f64)));
        let mut amp: f64 = (96485.33212331001 * (0.0001 * (10.0 * (f64::sqrt(1e-09) * f64::sqrt((scan / vt))))));
        let mut a = vec![0.0; (4 * n) as usize];
        let mut old = vec![0.0; (n + 1) as usize];
        let mut w = vec![0.0; (n + 1) as usize];
        let mut trace = vec![0.0; ((4 * half) + 2) as usize];
        let mut prev: f64 = 0.0;
        for i in 1..n {
            let mut x: f64 = mesh(i, n, end);
            let mut h0: f64 = (x - mesh((i - 1), n, end));
            let mut h1: f64 = (mesh((i + 1), n, end) - x);
            let mut l: f64 = (dt / (h0 * (h0 + h1)));
            let mut r: f64 = (dt / (h1 * (h0 + h1)));
            let mut d: f64 = (1.0 / (1.0 + ((l * (1.0 - prev)) + r)));
            prev = (r * d);
            a[((4 * i) as usize)] = l;
            a[(((4 * i) + 1) as usize)] = r;
            a[(((4 * i) + 2) as usize)] = d;
            a[(((4 * i) + 3) as usize)] = prev;
        }
        for j in 0..(n + 1) {
            old[(j as usize)] = far;
        }
        trace[0] = (-(span) * vt);
        for j in 1..((2 * half) + 1) {
            let mut p: i64 = (if (j <= half) { j } else { ((2 * half) - j) });
            let mut e: f64 = (span * ((((2 * p) as f64) / (half as f64)) - 1.0));
            let mut s: f64 = (1.0 / (1.0 + f64::exp(-(e))));
            prev = s;
            for i in 1..n {
                let mut x: f64 = old[(i as usize)];
                let mut b: f64 = (x + ((a[((4 * i) as usize)] * (old[((i - 1) as usize)] - x)) + (a[(((4 * i) + 1) as usize)] * (old[((i + 1) as usize)] - x))));
                prev = (a[(((4 * i) + 2) as usize)] * (b + (a[((4 * i) as usize)] * prev)));
                w[(i as usize)] = prev;
            }
            w[((n - 1) as usize)] += (far * a[(((4 * (n - 1)) + 3) as usize)]);
            prev = 0.0;
            for t in 0..(n - 1) {
                let mut i: i64 = ((n - 1) - t);
                prev = (w[(i as usize)] + (prev * a[(((4 * i) + 3) as usize)]));
                old[(i as usize)] = prev;
            }
            old[0] = s;
            trace[((2 * j) as usize)] = (e * vt);
            trace[(((2 * j) + 1) as usize)] = ((((s - old[1]) * d0) - ((s - old[2]) * d1)) * amp);
        }
        h = checksum(h, &trace, ((4 * half) + 2));
    }
    return h;
}

fn main() {
    let mut freq = vec![0.0; 60];
    let mut data = vec![0.0; 100 * 120];
    eis_fixture(&mut freq, &mut data, 60, 100);
    let wa = eis(100,60,&freq,&data);
    let wb = spm(20,40,1000);
    let wc = cv(10,128,400);
    let start = Instant::now();
    let a = eis(100,60,&freq,&data);
    let middle = Instant::now();
    let b = spm(20,40,1000);
    let last = Instant::now();
    let c = cv(10,128,400);
    let end = Instant::now();
    assert_eq!([wa, wb, wc], [a, b, c]);
    println!("{} {} {} {} {} {}", (middle-start).as_nanos(), (last-middle).as_nanos(), (end-last).as_nanos(), a, b, c);
}
