#![allow(unused_parens)]
// Fixed-size scalar reference kernels, shared algorithm with baseline.py.
use std::{env,fs,time::Instant};
fn b_require(x: bool) { assert!(x, "benchmark fixture invariant failed"); }
fn b_clamp(x: f64, l: f64, h: f64) -> f64 { x.max(l).min(h) }

fn b_wrap(x: f64) -> f64 {
    if ((0.0 <= x) && (x < 11.0)) {
        return x;
    }
    let y: f64 = (x - (11.0 * ((x / 11.0)).floor()));
    if (y < 0.0) {
        let r: f64 = (y + 11.0);
        if (r < 11.0) {
            return r;
        }
        return 0.0;
    }
    if (y >= 11.0) {
        return 0.0;
    }
    return y;
}

fn b_image(d: f64) -> f64 {
    if (d > 5.5) {
        return (d - 11.0);
    }
    if (d < (-5.5)) {
        return (d + 11.0);
    }
    return d;
}

fn b_center(q: &[f64], o: i64) -> i64 {
    let x: i64 = std::cmp::min(3, ((((q[(o) as usize] / 11.0) * 4.0)) as i64));
    let y: i64 = std::cmp::min(3, ((((q[((o + 1)) as usize] / 11.0) * 4.0)) as i64));
    let z: i64 = std::cmp::min(3, ((((q[((o + 2)) as usize] / 11.0) * 4.0)) as i64));
    return (x + (4 * (y + (4 * z))));
}

fn b_neighbor(c: i64, d: i64) -> i64 {
    if (d == 0) {
        return c;
    }
    if (d == 1) {
        return ((c + 1) & 3);
    }
    return ((c + 3) & 3);
}

fn b_accum(out: &mut [f64], i: i64, x: f64) {
    let y: f64 = (x - out[((i + 10)) as usize]);
    let old: f64 = out[(i) as usize];
    let s: f64 = (old + y);
    out[(i) as usize] = s;
    out[((i + 10)) as usize] = ((s - old) - y);
}

fn b_pair(q: &[f64], i: i64, j: i64, wc: f64, fc: f64, out: &mut [f64]) {
    let x: f64 = b_image((q[(i) as usize] - q[(j) as usize]));
    let y: f64 = b_image((q[((i + 1)) as usize] - q[((j + 1)) as usize]));
    let z: f64 = b_image((q[((i + 2)) as usize] - q[((j + 2)) as usize]));
    let d2: f64 = (((x * x) + (y * y)) + (z * z));
    if (d2 >= 6.25) {
        return;
    }
    let rr: f64 = (d2).sqrt();
    let ir: f64 = (1.0 / rr);
    let p: f64 = (1.0 / d2);
    let s: f64 = ((p * p) * p);
    let d: f64 = ((24.0 * ir) * (s * ((2.0 * s) - 1.0)));
    let a: f64 = (ir * (d - fc));
    let fx: f64 = (a * x);
    let fy: f64 = (a * y);
    let fz: f64 = (a * z);
    out[(i) as usize] += fx;
    out[((i + 1)) as usize] += fy;
    out[((i + 2)) as usize] += fz;
    out[(j) as usize] -= fx;
    out[((j + 1)) as usize] -= fy;
    out[((j + 2)) as usize] -= fz;
    b_accum(&mut *out, 1500, ((((4.0 * s) * (s - 1.0)) - wc) + ((rr - 2.5) * fc)));
    b_accum(&mut *out, 1501, (x * fx));
    b_accum(&mut *out, 1502, (x * fy));
    b_accum(&mut *out, 1503, (x * fz));
    b_accum(&mut *out, 1504, (y * fx));
    b_accum(&mut *out, 1505, (y * fy));
    b_accum(&mut *out, 1506, (y * fz));
    b_accum(&mut *out, 1507, (z * fx));
    b_accum(&mut *out, 1508, (z * fy));
    b_accum(&mut *out, 1509, (z * fz));
}

fn b_forces(q: &[f64], w: &mut [f64], links: &mut [i32], out: &mut [f64]) {
    for i in 0..1520 {
        out[(i) as usize] = 0.0;
    }
    for i in 0..64 {
        links[(i) as usize] = ((-1)) as i32;
    }
    for i in 0..1500 {
        w[(i) as usize] = b_wrap(q[(i) as usize]);
    }
    for i in 0..500 {
        let a: i64 = (499 - i);
        let cell: i64 = b_center(w, (3 * a));
        links[((64 + a)) as usize] = ((links[(cell) as usize] as i64)) as i32;
        links[(cell) as usize] = (a) as i32;
    }
    let sc: f64 = ((0.16 * 0.16) * 0.16);
    let wc: f64 = ((4.0 * sc) * (sc - 1.0));
    let fc: f64 = ((24.0 * 0.4) * (sc * ((2.0 * sc) - 1.0)));
    for i in 0..500 {
        let home: i64 = b_center(w, (3 * i));
        for dz in 0..3 {
            let cz: i64 = b_neighbor((home / 16), dz);
            for dy in 0..3 {
                let cy: i64 = b_neighbor(((home / 4) & 3), dy);
                for dx in 0..3 {
                    let cx: i64 = b_neighbor((home & 3), dx);
                    let mut j: i64 = (links[((cx + (4 * (cy + (4 * cz))))) as usize] as i64);
                    while (j >= 0) {
                        if (i < j) {
                            b_pair(w, (3 * i), (3 * j), wc, fc, &mut *out);
                        }
                        j = (links[((64 + j)) as usize] as i64);
                    }
                }
            }
        }
    }
}

fn b_next_seed(seed: i64) -> i64 {
    return ((48271 * seed) % 2147483647);
}

fn b_kinetic(v: &[f64]) -> f64 {
    let mut k: f64 = 0.0;
    for i in 0..500 {
        let o: i64 = (3 * i);
        k += (((v[(o) as usize] * v[(o) as usize]) + (v[((o + 1)) as usize] * v[((o + 1)) as usize])) + (v[((o + 2)) as usize] * v[((o + 2)) as usize]));
    }
    return (0.5 * k);
}

fn b_trajectory(q0: &[f64], v0: &[f64], steps: i64, stochastic: bool, out: &mut [f64]) {
    let mut q = vec![0.0; 1500];
    let mut v = vec![0.0; 1500];
    let mut w = vec![0.0; 1500];
    let mut f = vec![0.0; 1520];
    let mut links = vec![0; 564];
    for i in 0..1500 {
        q[(i) as usize] = q0[(i) as usize];
        v[(i) as usize] = v0[(i) as usize];
    }
    let mut seed: i64 = 16271;
    let dt: f64 = 0.002;
    let h: f64 = 0.001;
    let decay: f64 = (((-0.8) * dt)).exp();
    let sd: f64 = ((0.7 * (1.0 - (((-1.6) * dt)).exp()))).sqrt();
    b_forces(&q, &mut w, &mut links, &mut f);
    let e0: f64 = (b_kinetic(&v) + f[(1500) as usize]);
    let mut drift: f64 = 0.0;
    let mut km: f64 = 0.0;
    let mut um: f64 = 0.0;
    for step in 0..steps {
        for i in 0..1500 {
            v[(i) as usize] += (h * f[(i) as usize]);
        }
        if stochastic {
            for i in 0..1500 {
                q[(i) as usize] += (h * v[(i) as usize]);
            }
            for i in 0..750 {
                seed = b_next_seed(seed);
                let rr: f64 = (((-2.0) * ((((seed) as f64) * 4.656612875245797e-10)).ln())).sqrt();
                seed = b_next_seed(seed);
                let a: f64 = (((seed) as f64) * 2.9258361598967697e-09);
                v[((2 * i)) as usize] = ((decay * v[((2 * i)) as usize]) + (sd * (rr * (a).cos())));
                v[(((2 * i) + 1)) as usize] = ((decay * v[(((2 * i) + 1)) as usize]) + (sd * (rr * (a).sin())));
            }
            for i in 0..1500 {
                q[(i) as usize] += (h * v[(i) as usize]);
            }
        } else {
            for i in 0..1500 {
                q[(i) as usize] += (dt * v[(i) as usize]);
            }
        }
        b_forces(&q, &mut w, &mut links, &mut f);
        for i in 0..1500 {
            v[(i) as usize] += (h * f[(i) as usize]);
        }
        let ke: f64 = b_kinetic(&v);
        let u: f64 = f[(1500) as usize];
        drift = (drift).max((((ke + u) - e0)).abs());
        km += ((ke - km) / (((step + 1)) as f64));
        um += ((u - um) / (((step + 1)) as f64));
    }
    out[(4510) as usize] = e0;
    out[(4511) as usize] = drift;
    out[(4512) as usize] = km;
    out[(4513) as usize] = um;
    for i in 0..1500 {
        out[(i) as usize] = q[(i) as usize];
        out[((1500 + i)) as usize] = v[(i) as usize];
    }
    for i in 0..1510 {
        out[((3000 + i)) as usize] = f[(i) as usize];
    }
}

fn b_row(dot: &[f64], x: &[f64], o: i64) -> f64 {
    let mut r: f64 = 0.0;
    for j in 0..6 {
        r += (dot[((o + j)) as usize] * x[(j) as usize]);
    }
    return r;
}

fn b_polynomial(z: f64, b: f64, c: f64, d: f64) -> f64 {
    return ((z * ((z * (z + b)) + c)) + d);
}

fn b_polish(z0: f64, b: f64, c: f64, d: f64) -> f64 {
    let mut z: f64 = z0;
    for _i in 0..3 {
        let der: f64 = ((z * ((3.0 * z) + (2.0 * b))) + c);
        if (der != 0.0) {
            let step: f64 = (b_polynomial(z, b, c, d) / der);
            if ((step).abs() < (1e-08 + (0.25 * (z).abs()))) {
                z -= step;
            }
        }
    }
    return z;
}

fn b_cbrt(x: f64) -> f64 {
    if (x == 0.0) {
        return 0.0;
    }
    let a: f64 = (x).abs();
    let y: f64 = (((a).ln() / 3.0)).exp();
    let u: f64 = (((2.0 * y) + (a / (y * y))) / 3.0);
    if (x < 0.0) {
        return (-u);
    }
    return u;
}

fn b_attraction(a: f64, b: f64, z: f64) -> f64 {
    let den: f64 = (z - (0.41421356237309503 * b));
    let x: f64 = ((2.82842712474619 * b) / den);
    if (x < 1e-08) {
        return ((a / den) * (1.0 - (0.5 * x)));
    }
    return ((a / den) * ((x).ln_1p() / x));
}

fn b_gibbs(a: f64, b: f64, z: f64) -> f64 {
    return (((z - 1.0) - ((z - b)).ln()) - b_attraction(a, b, z));
}

fn b_eos_root(a: f64, b: f64, phase: i64) -> f64 {
    let c2: f64 = ((2.0 * b) - (1.0 + b));
    let c1: f64 = (a + ((-(b * b)) - ((2.0 * b) * (1.0 + b))));
    let c0: f64 = (-(((-(b * b)) * (1.0 + b)) + (a * b)));
    let t: f64 = (c2 / 3.0);
    let p: f64 = ((c1 - (c2 * t)) / 3.0);
    let q: f64 = ((-0.5) * (c0 + (t * ((2.0 * (t * t)) - c1))));
    let disc: f64 = ((q * q) + (p * (p * p)));
    if ((p < 0.0) && (disc <= 0.0)) {
        let rad: f64 = (2.0 * ((-p)).sqrt());
        let t0: f64 = ((((0.0_f64).max((-disc))).sqrt()).atan2(q) / 3.0);
        let z0: f64 = b_polish(((rad * ((t0 + 2.0943951023931957)).cos()) - t), c2, c1, c0);
        let z1: f64 = b_polish(((rad * ((t0 - 2.0943951023931957)).cos()) - t), c2, c1, c0);
        let z2: f64 = b_polish(((rad * (t0).cos()) - t), c2, c1, c0);
        let mut l: f64 = z0;
        if (l <= b) {
            l = z1;
        }
        if (l <= b) {
            l = z2;
        }
        if (phase < 0) {
            return l;
        }
        if ((phase == 0) && (b_gibbs(a, b, l) < b_gibbs(a, b, z2))) {
            return l;
        }
        return z2;
    }
    let mut s: f64 = ((0.0_f64).max(disc)).sqrt();
    if (q < 0.0) {
        s = (-s);
    }
    let u: f64 = b_cbrt((q + s));
    let mut v: f64 = 0.0;
    if (u != 0.0) {
        v = ((-p) / u);
    }
    return b_polish(((u + v) - t), c2, c1, c0);
}

fn b_phase_state(aa: &[f64], bb: &[f64], dd: &[f64], rt: f64, x: &[f64], phase: i64, phi: &mut [f64]) -> f64 {
    let mut ab = vec![0.0; 6];
    let mut a: f64 = 0.0;
    let mut b: f64 = 0.0;
    let mut d: f64 = 0.0;
    for i in 0..6 {
        ab[(i) as usize] = b_row(aa, x, (6 * i));
        a += (x[(i) as usize] * ab[(i) as usize]);
        b += (x[(i) as usize] * bb[(i) as usize]);
        d += (x[(i) as usize] * b_row(dd, x, (6 * i)));
    }
    let z: f64 = b_eos_root(a, b, phase);
    b_require((z > b));
    let lg: f64 = ((z - b)).ln();
    let l: f64 = b_attraction(a, b, z);
    for i in 0..6 {
        let bi: f64 = (bb[(i) as usize] / b);
        phi[(i) as usize] = (((bi * (z - 1.0)) - lg) - (l * ((2.0 * (ab[(i) as usize] / a)) - bi)));
    }
    let dl: f64 = ((d / a) * l);
    phi[(6) as usize] = (rt * (((z - 1.0) - l) + dl));
    phi[(7) as usize] = (8.31446261815324 * (lg + dl));
    return z;
}

fn b_weights(z: &[f64], w: &[f64], f: &[f64], sign: f64, out: &mut [f64]) {
    let mut s: f64 = 0.0;
    for i in 0..6 {
        out[(i) as usize] = (z[(i) as usize] * (b_clamp((sign * (w[(i) as usize] - f[(i) as usize])), (-500.0), 500.0)).exp());
        s += out[(i) as usize];
    }
    for i in 0..6 {
        out[(i) as usize] /= s;
    }
}

fn b_tangent_gap(z: &[f64], trial: &[f64], lf: &[f64], phi: &[f64]) -> f64 {
    let mut tpd: f64 = 0.0;
    for i in 0..6 {
        tpd += (trial[(i) as usize] * (((trial[(i) as usize]).ln() - (z[(i) as usize]).ln()) + (phi[(i) as usize] - lf[(i) as usize])));
    }
    return tpd;
}

fn b_unstable(aa: &[f64], bb: &[f64], dd: &[f64], rt: f64, z: &[f64], lf: &[f64], wilson: &[f64], phase: i64) -> bool {
    let mut old = vec![0.0; 6];
    let mut new = vec![0.0; 6];
    let mut phi = vec![0.0; 8];
    let zero = vec![0.0; 6];
    b_weights(z, wilson, &zero, ((phase) as f64), &mut old);
    for _i in 0..140 {
        b_phase_state(aa, bb, dd, rt, &old, 0, &mut phi);
        if (b_tangent_gap(z, &old, lf, &phi) < (-1e-10)) {
            return true;
        }
        b_weights(z, lf, &phi, 1.0, &mut new);
        let mut d: f64 = 0.0;
        let mut dz: f64 = 0.0;
        for i in 0..6 {
            d = (d).max(((old[(i) as usize] - new[(i) as usize])).abs());
            dz = (dz).max(((z[(i) as usize] - new[(i) as usize])).abs());
            old[(i) as usize] = new[(i) as usize];
        }
        if ((d < 1e-09) || (dz < 1e-09)) {
            return false;
        }
    }
    b_require(false);
    return false;
}

fn b_rr(z: &[f64], k: &[f64], b: f64) -> f64 {
    let mut f: f64 = 0.0;
    for i in 0..6 {
        f += (z[(i) as usize] * ((k[(i) as usize] - 1.0) / ((1.0 - b) + (b * k[(i) as usize]))));
    }
    return f;
}

fn b_rr_beta(z: &[f64], k: &[f64]) -> f64 {
    let mut l: f64 = 0.0;
    let mut h: f64 = 1.0;
    let mut b: f64 = 0.5;
    for _i in 0..80 {
        let mut f: f64 = 0.0;
        let mut d: f64 = 0.0;
        for i in 0..6 {
            let r: f64 = ((k[(i) as usize] - 1.0) / ((1.0 - b) + (b * k[(i) as usize])));
            let v: f64 = (z[(i) as usize] * r);
            f += v;
            d -= (v * r);
        }
        if ((f).abs() < 1e-16) {
            return b;
        }
        if (f > 0.0) {
            l = b;
        }
        if (f < 0.0) {
            h = b;
        }
        let mid: f64 = (0.5 * (l + h));
        if ((mid == l) || (mid == h)) {
            return mid;
        }
        let v0: f64 = (b - (f / d));
        b = mid;
        if ((v0 > l) && (v0 < h)) {
            b = v0;
        }
    }
    return b;
}

fn b_flash(c: &[f64], z: &[f64], temp: f64, pres: f64, o: i64, out: &mut [f64]) {
    let mut a = vec![0.0; 6];
    let mut bb = vec![0.0; 6];
    let mut aa = vec![0.0; 36];
    let mut dd = vec![0.0; 36];
    let mut slope = vec![0.0; 6];
    let rt: f64 = (8.31446261815324 * temp);
    let mut w = vec![0.0; 6];
    let mut k = vec![0.0; 6];
    let mut x = vec![0.0; 6];
    let mut y = vec![0.0; 6];
    let mut l = vec![0.0; 8];
    let mut v = vec![0.0; 8];
    for i in 0..6 {
        let tr: f64 = (temp / c[((3 * i)) as usize]);
        let pc: f64 = c[(((3 * i) + 1)) as usize];
        let om: f64 = c[(((3 * i) + 2)) as usize];
        let kap: f64 = (0.37464 + (om * (1.54226 - (0.26992 * om))));
        let s: f64 = (1.0 + (kap * (1.0 - (tr).sqrt())));
        let p: f64 = (pres / pc);
        let base: f64 = (((0.4572355289213822 * p)).sqrt() / tr);
        a[(i) as usize] = (base * (s).abs());
        let mut sign: f64 = (-0.5);
        if (s < 0.0) {
            sign = 0.5;
        }
        slope[(i) as usize] = (sign * (base * (kap * (tr).sqrt())));
        bb[(i) as usize] = (0.07779607390388846 * (p / tr));
        w[(i) as usize] = b_clamp((((pc).ln() - (pres).ln()) + ((5.373 * (1.0 + om)) * (1.0 - (c[((3 * i)) as usize] / temp)))), (-40.0), 40.0);
    }
    for i in 0..6 {
        for j in 0..6 {
            aa[(((6 * i) + j)) as usize] = (a[(i) as usize] * a[(j) as usize]);
            dd[(((6 * i) + j)) as usize] = ((a[(i) as usize] * slope[(j) as usize]) + (a[(j) as usize] * slope[(i) as usize]));
        }
    }
    let mut lf = vec![0.0; 8];
    b_phase_state(&aa, &bb, &dd, rt, z, 0, &mut lf);
    let mut uv: bool = b_unstable(&aa, &bb, &dd, rt, z, &lf, &w, 1);
    if (!uv) {
        uv = b_unstable(&aa, &bb, &dd, rt, z, &lf, &w, (-1));
    }
    b_require(uv);
    for _i in 0..140 {
        for i in 0..6 {
            k[(i) as usize] = (b_clamp(w[(i) as usize], (-60.0), 60.0)).exp();
        }
        b_require(((b_rr(z, &k, 0.0) > 0.0) && (b_rr(z, &k, 1.0) < 0.0)));
        let beta: f64 = b_rr_beta(z, &k);
        for i in 0..6 {
            x[(i) as usize] = (z[(i) as usize] / ((1.0 - beta) + (beta * k[(i) as usize])));
            y[(i) as usize] = (k[(i) as usize] * x[(i) as usize]);
        }
        let lz: f64 = b_phase_state(&aa, &bb, &dd, rt, &x, 0, &mut l);
        let vz: f64 = b_phase_state(&aa, &bb, &dd, rt, &y, 0, &mut v);
        let mut err: f64 = 0.0;
        let mut sep: f64 = 0.0;
        for i in 0..6 {
            let eq: f64 = (l[(i) as usize] - v[(i) as usize]);
            err = (err).max(((w[(i) as usize] - eq)).abs());
            sep = (sep).max(((x[(i) as usize] - y[(i) as usize])).abs());
            w[(i) as usize] = eq;
        }
        b_require((sep >= 1e-08));
        if (err < 2e-12) {
            let dg: f64 = (((1.0 - beta) * b_tangent_gap(z, &x, &lf, &l)) + (beta * b_tangent_gap(z, &y, &lf, &v)));
            b_require(((dg < 0.0) && (lz <= vz)));
            out[(o) as usize] = beta;
            out[((o + 1)) as usize] = lz;
            out[((o + 2)) as usize] = vz;
            for i in 0..6 {
                out[(((o + 3) + i)) as usize] = x[(i) as usize];
                out[(((o + 9) + i)) as usize] = y[(i) as usize];
            }
            out[((o + 15)) as usize] = l[(6) as usize];
            out[((o + 16)) as usize] = l[(7) as usize];
            out[((o + 17)) as usize] = v[(6) as usize];
            out[((o + 18)) as usize] = v[(7) as usize];
            return;
        }
    }
    b_require(false);
}

fn b_flash_batch(c: &[f64], z: &[f64], n: i64, out: &mut [f64]) {
    for i in 0..n {
        let temp: f64 = (276.0 + ((((i % 32)) as f64) * 0.25));
        let press: f64 = (1590000.0 + (((((i / 32) % 64)) as f64) * 5000.0));
        b_flash(c, z, temp, press, (19 * i), &mut *out);
    }
}

fn b_digest(a: &[f64], n: i64, scale: f64) -> i64 {
    let mut h: i64 = 2166136261;
    for i in 0..n {
        let q: i64 = (((a[(i) as usize] * scale)) as i64);
        h = (((h ^ (q & 4294967295)) * 16777619) & 4294967295);
    }
    return h;
}

fn main() {
    let bytes=fs::read(env::args().nth(1).expect("fixture path")).expect("read fixture");
    b_require(bytes.len()==3024*8);
    let d:Vec<f64>=bytes.chunks_exact(8).map(|word|f64::from_le_bytes(word.try_into().unwrap())).collect();
    b_require(d.iter().all(|x|x.is_finite()));
    let (q,v,c,z)=(&d[..1500],&d[1500..3000],&d[3000..3018],&d[3018..]);
    let (mut a, mut b, mut batch)=(vec![0.0;4514], vec![0.0;4514], vec![0.0;38000]);
    b_trajectory(q,v,1,false,&mut a); b_trajectory(q,v,1,true,&mut b); b_flash_batch(c,z,1,&mut batch);
    let t0=Instant::now(); b_trajectory(q,v,100,false,&mut a);
    let t1=Instant::now(); b_trajectory(q,v,80,true,&mut b);
    let t2=Instant::now(); b_flash_batch(c,z,2000,&mut batch);
    let t3=Instant::now();
    println!("{} {} {} {} {} {}", (t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),
        b_digest(&a,4514,1e5),b_digest(&b,4514,1e5),b_digest(&batch,38000,1e6));
}
