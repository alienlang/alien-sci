//! Scalar reference. Keep numerical kernels in sync with baseline.py.
#![allow(unused_mut, unused_parens)]
use std::time::Instant;

fn reference(x: f64, mut h: i64) -> i64 {
    return (((h * 127) + (((x * 100000.0) + 0.5) as i64)) % 2147483647);
}

fn kval(a: usize, temp: f64, prop: &[f64]) -> f64 {
    return (((2.302585092994046 * prop[a]) - ((2.302585092994046 * prop[(a + 1)]) / (temp + prop[(a + 2)])))).exp();
}

fn bubble(x: &[f64], row: usize, mut temp: f64, prop: &[f64]) -> f64 {
    let mut lo: f64 = 320.0;
    let mut hi: f64 = (1600.0 / 4.2);
    for it in 0..65 {
        let mut val: f64 = 0.0;
        let mut deriv: f64 = 0.0;
        for i in 0..5 {
            let mut a: usize = (i * 5);
            let mut den: f64 = (temp + prop[(a + 2)]);
            let mut y: f64 = (x[(row + i)] * kval(a, temp, prop));
            val = (val + y);
            deriv = (deriv + (y * (((2.302585092994046 * prop[(a + 1)]) / den) / den)));
        }
        let mut f: f64 = (val - 1.0);
        if (((f).abs() < 4e-16) || (lo == hi) || (it == 64)) {
            return temp;
        }
        if (f < 0.0) {
            lo = temp;
        }
        if (f > 0.0) {
            hi = temp;
        }
        let mut z: f64 = (temp - (f / deriv));
        if !((z > lo) && (z < hi)) {
            z = (lo + (0.5 * (hi - lo)));
        }
        if (z == temp) {
            return temp;
        }
        temp = z;
    }
    return temp;
}

fn certified(x: &[f64], y: &[f64], ls: &[f64], vs: &[f64], feed: &[f64]) -> i64 {
    let mut err: f64 = 0.0;
    for j in 0..20 {
        let mut sx: f64 = 0.0;
        let mut sy: f64 = 0.0;
        for i in 0..5 {
            let mut n: usize = ((j * 5) + i);
            let mut inflow: f64 = 0.0;
            let mut outflow: f64 = (vs[1] * x[n]);
            let mut vf: f64 = 0.0;
            let mut vfout: f64 = 0.0;
            let mut f: f64 = 0.0;
            if (j < 19) {
                vf = (vs[(j + 1)] * y[(n + 5)]);
            }
            if (j > 0) {
                inflow = (ls[(j - 1)] * x[(n - 5)]);
                outflow = (ls[j] * x[n]);
                vfout = (vs[j] * y[n]);
            }
            if (j == 9) {
                f = feed[i];
            }
            err = (err).max((((inflow - outflow) + ((vf - vfout) + f))).abs());
            sx = (sx + x[n]);
            sy = (sy + y[n]);
        }
        if !((((sx - 1.0)).abs() < 5e-14) && (((sy - 1.0)).abs() < 5e-14)) {
            return 0;
        }
    }
    for i in 0..5 {
        err = (err).max((((feed[i] - (0.43 * x[i])) - ((1.0 - 0.43) * x[(95 + i)]))).abs());
    }
    if (err < 8e-14) {
        return 1;
    }
    return 0;
}

fn column(index: usize, mut h: i64, prop: &[f64]) -> i64 {
    let mut feed = [0.0; 5];
    let mut dz: f64 = (((index % 17) as f64) / 1000.0);
    feed[0] = (0.23 + dz);
    feed[1] = (0.18 - dz);
    feed[2] = 0.31;
    feed[3] = 0.19;
    feed[4] = 0.09;
    let mut xd: f64 = 0.43;
    let mut rr: f64 = (2.4 + (((index % 23) as f64) / 40.0));
    let mut x = [0.0; 100];
    let mut k = [0.0; 100];
    let mut y = [0.0; 100];
    let mut nx = [0.0; 100];
    let mut ts = [(320.0 + (0.5 * ((1600.0 / 4.2) - 320.0))); 20];
    let mut hl = [0.0; 20];
    let mut hv = [0.0; 20];
    let mut ls = [0.0; 20];
    let mut vs = [0.0; 20];
    let mut cs = [0.0; 20];
    let mut ds = [0.0; 20];
    for i in 0..100 {
        x[i] = feed[(i % 5)];
    }
    for _ in 0..4096 {
        for j in 0..20 {
            let mut row: usize = (j * 5);
            ts[j] = bubble(&x, row, ts[j], prop);
            hl[j] = 0.0;
            hv[j] = 0.0;
            for i in 0..5 {
                let mut n: usize = (row + i);
                let mut a: usize = (i * 5);
                k[n] = kval(a, ts[j], prop);
                y[n] = (x[n] * k[n]);
                let mut s: f64 = (prop[(a + 3)] * (ts[j] - 298.15));
                hl[j] = (hl[j] + (x[n] * s));
                hv[j] = (hv[j] + (y[n] * (s + prop[(a + 4)])));
            }
        }
        ls[0] = (xd * rr);
        vs[1] = (ls[0] + xd);
        for j in 1..19 {
            let mut f: f64 = 0.0;
            let mut hf: f64 = 0.0;
            if (j >= 9) {
                f = 1.0;
            }
            if (j == 9) {
                hf = 0.095;
            }
            let mut off: f64 = (f - xd);
            vs[(j + 1)] = ((((vs[j] * hv[j]) - (ls[(j - 1)] * hl[(j - 1)])) + ((off * hl[j]) - hf)) / (hv[(j + 1)] - hl[j]));
            ls[j] = (vs[(j + 1)] + off);
        }
        ls[19] = (1.0 - xd);
        for i in 0..5 {
            cs[0] = -k[(5 + i)];
            ds[0] = 0.0;
            for j in 1..20 {
                let mut n: usize = ((j * 5) + i);
                let mut low: f64 = -ls[(j - 1)];
                let mut up: f64 = 0.0;
                let mut source: f64 = 0.0;
                if (j < 19) {
                    up = -(vs[(j + 1)] * k[(n + 5)]);
                }
                if (j == 9) {
                    source = feed[i];
                }
                let mut den: f64 = ((ls[j] + (vs[j] * k[n])) - (low * cs[(j - 1)]));
                cs[j] = (up / den);
                ds[j] = ((source - (low * ds[(j - 1)])) / den);
            }
            let mut nxt: f64 = 0.0;
            for j in (0..20).rev() {
                nxt = (ds[j] - (cs[j] * nxt));
                nx[((j * 5) + i)] = nxt;
            }
        }
        let mut defect: f64 = 0.0;
        for j in 0..20 {
            let mut total: f64 = 0.0;
            let mut row: usize = (j * 5);
            for i in 0..5 {
                total = (total + nx[(row + i)]);
            }
            defect = (defect).max(((total - 1.0)).abs());
            for i in 0..5 {
                let mut n: usize = (row + i);
                nx[n] = (nx[n] / total);
            }
        }
        if ((defect < 2e-14) && (certified(&x, &y, &ls, &vs, &feed) != 0)) {
            for i in 0..100 {
                h = reference(x[i], h);
                h = reference(y[i], h);
            }
            for j in 0..20 {
                h = reference((ts[j] / 1000.0), h);
                h = reference(ls[j], h);
                h = reference(vs[j], h);
            }
            h = reference((vs[1] * (hv[1] - hl[0])), h);
            h = reference((((ls[19] * hl[19]) - (ls[18] * hl[18])) + (vs[19] * hv[19])), h);
            return h;
        }
        for i in 0..100 {
            x[i] = nx[i];
        }
    }
    return -1;
}

fn ergun(eps: f64, dp: f64, rho: f64, mu: f64, u: f64, length: f64) -> f64 {
    let mut solid: f64 = (1.0 - eps);
    let mut geom: f64 = ((solid / dp) / (eps * (eps * eps)));
    let mut a: f64 = (((150.0 * mu) / dp) * (solid * geom));
    let mut b: f64 = ((1.75 * rho) * geom);
    return (length * (u * (a + (b * u))));
}

fn rates(order: usize, t0: f64, rise: f64, cool: f64, logda: f64, drop: f64, x: f64, u: f64, p2: f64, d: &mut [f64], off: usize) -> () {
    let mut temp: f64 = ((t0 + (rise * x)) + u);
    let mut tr: f64 = (temp / t0);
    let mut c: f64 = ((1.0 - x) * ((p2).sqrt() / tr));
    if (order == 2) {
        c = (c * c);
    }
    d[off] = (((logda - (620.0 / temp))).exp() * c);
    d[(off + 1)] = (cool * (295.0 - temp));
    d[(off + 2)] = (drop * tr);
}

fn reactor(i: usize, mut h: i64) -> i64 {
    let mut t0: f64 = (310.0 + ((i % 7) as f64));
    let mut rise: f64 = (120.0 + ((i % 31) as f64));
    let mut a: f64 = (2.0 + (((i % 23) as f64) * 0.07));
    let mut tau: f64 = (1.2 + (((i % 13) as f64) * 0.04));
    let mut u0: f64 = (0.12 + (((i % 17) as f64) * 0.004));
    let mut order: usize = ((i % 2) + 1);
    let mut cool: f64 = (tau * 0.08);
    let mut logda: f64 = ((tau).ln() + (a).ln());
    let mut drop: f64 = (-2.0 * (3.0 * (ergun(0.4, 0.004, 3.0, 1.8e-05, u0, 1.0) / 480000.0)));
    let mut x: f64 = 0.0;
    let mut u: f64 = 0.0;
    let mut p: f64 = 1.0;
    let mut dt: f64 = (1.0 / 500.0);
    let mut hh: f64 = (dt * 0.5);
    let mut dd: f64 = (dt / 6.0);
    let mut d = [0.0; 12];
    for _ in 0..500 {
        rates(order, t0, rise, cool, logda, drop, x, u, p, &mut d, 0);
        rates(order, t0, rise, cool, logda, drop, (x + (hh * d[0])), (u + (hh * d[1])), (p + (hh * d[2])), &mut d, 3);
        rates(order, t0, rise, cool, logda, drop, (x + (hh * d[3])), (u + (hh * d[4])), (p + (hh * d[5])), &mut d, 6);
        rates(order, t0, rise, cool, logda, drop, (x + (dt * d[6])), (u + (dt * d[7])), (p + (dt * d[8])), &mut d, 9);
        x = (x + (dd * ((d[0] + d[9]) + (2.0 * (d[3] + d[6])))));
        u = (u + (dd * ((d[1] + d[10]) + (2.0 * (d[4] + d[7])))));
        p = (p + (dd * ((d[2] + d[11]) + (2.0 * (d[5] + d[8])))));
    }
    return reference((p).sqrt(), reference((((t0 + (rise * x)) + u) / 1000.0), reference(x, h)));
}

fn decay(x: f64) -> f64 {
    if (x < 0.0001) {
        return (x * (1.0 + (x * (-0.5 + (x * (0.16666666666666666 + (x * -0.041666666666666664)))))));
    }
    return (1.0 - (-x).exp());
}

fn packed(i: usize, mut h: i64) -> i64 {
    let mut eps: f64 = (0.36 + (((i % 61) as f64) * 0.001));
    let mut dp: f64 = (0.002 + (((i % 79) as f64) * 5e-05));
    let mut rho: f64 = (1.1 + (((i % 41) as f64) * 0.025));
    let mut mu: f64 = (1.8e-05 + (((i % 23) as f64) * 5e-08));
    let mut u: f64 = (0.05 + (((i % 97) as f64) * 0.002));
    let mut loss: f64 = ergun(eps, dp, rho, mu, u, 2.5);
    let mut ar: f64 = ((((((9.81 * dp) * dp) * dp) * rho) * (2400.0 - rho)) / (mu * mu));
    let mut w: f64 = (0.0408 * ar);
    let mut re: f64 = (w / (33.7 + ((1135.69 + w)).sqrt()));
    let mut a: f64 = (0.6 + (((i % 81) as f64) * 0.01));
    let mut n: f64 = ((2 + (i % 17)) as f64);
    let mut frac: f64 = (n / (n + 1.0));
    if (a != 1.0) {
        let mut lh: f64 = (((a - 1.0)).ln_1p()).abs();
        frac = (decay((n * lh)) / decay(((n + 1.0) * lh)));
        if (a < 1.0) {
            frac = (frac * a);
        }
    }
    return reference(frac, reference((re / 100.0), reference((loss / 10000.0), h)));
}

fn main() {
    let prop = [5.0, 1600.0, 0.0, 0.002, 1.0, 4.8, 1600.0, 0.0, 0.0021, 1.05, 4.6, 1600.0, 0.0, 0.0022, 1.1, 4.4, 1600.0, 0.0, 0.0023, 1.15, 4.2, 1600.0, 0.0, 0.0024, 1.2];
    let work = std::env::args().nth(1).expect("workload argument");
    let mut h = 1;
    let begin = Instant::now();
    match work.as_str() {
        "mesh" => for i in 0..100 {
            h = column(i, h, &prop);
            assert!(h >= 0, "MESH did not converge");
        },
        "pbr" => for i in 0..100 { h = reactor(i, h); },
        "packed" => for i in 0..50000 { h = packed(i, h); },
        _ => panic!("unknown workload"),
    }
    println!("{} {} {}", work, begin.elapsed().as_nanos(), h);
}
