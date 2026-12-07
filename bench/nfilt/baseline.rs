//! Scalar packed baseline: Householder SR-UKF/URTS, bootstrap PF and Joseph EKF IMM.
#![allow(unused_mut, unused_parens)]
use std::time::Instant;

fn require(ok: bool) { assert!(ok); }
fn advance_rng(z: u64) -> u64 { z.wrapping_add(0x9e3779b97f4a7c15) }
fn uniform(mut z: u64) -> f64 {
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    ((z ^ (z >> 31)) >> 11) as f64 / 9007199254740992.0
}

fn copy_span(a: &[f64], i: usize, b: &mut [f64], j: usize, n: usize) {
    for k in 0..n {
        b[(j + k)] = a[(i + k)];
    }
}

fn mm(a: &[f64], b: &[f64], out: &mut [f64], m: usize, n: usize, p: usize, transpose: usize) {
    for i in 0..m {
        for j in 0..p {
            let mut s: f64 = 0.0_f64;
            for k in 0..n {
                let mut index: usize = ((k * p) + j);
                if transpose == 1 {
                    index = ((j * n) + k);
                }
                s += (a[((i * n) + k)] * b[index]);
            }
            out[((i * p) + j)] = s;
        }
    }
}

fn ident(out: &mut [f64], n: usize, variance: f64) {
    for i in 0..n {
        out[(i * (n + 1))] = variance;
    }
}

fn sym(a: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..i {
            let mut v: f64 = ((0.5_f64 * a[((i * n) + j)]) + (0.5_f64 * a[((j * n) + i)]));
            a[((i * n) + j)] = v;
            a[((j * n) + i)] = v;
        }
    }
}

fn chol(a: &[f64], l: &mut [f64], n: usize) {
    for i in 0..n {
        for j in 0..(i + 1) {
            let mut v: f64 = a[((i * n) + j)];
            for k in 0..j {
                v -= (l[((i * n) + k)] * l[((j * n) + k)]);
            }
            if i == j {
                require(v > 0.0_f64);
                l[((i * n) + j)] = (v).sqrt();
            } else {
                l[((i * n) + j)] = (v / l[((j * n) + j)]);
            }
        }
    }
}

fn solve(b: &[f64], l: &[f64], x: &mut [f64], rows: usize, n: usize) {
    for i in 0..rows {
        for j in 0..n {
            let mut v: f64 = b[((i * n) + j)];
            for k in 0..j {
                v -= (l[((j * n) + k)] * x[((i * n) + k)]);
            }
            x[((i * n) + j)] = (v / l[((j * n) + j)]);
        }
        for z in 0..n {
            let mut j: usize = ((n - 1) - z);
            let mut v: f64 = x[((i * n) + j)];
            for k in (j + 1)..n {
                v -= (l[((k * n) + j)] * x[((i * n) + k)]);
            }
            x[((i * n) + j)] = (v / l[((j * n) + j)]);
        }
    }
}

fn likelihood(d: &[f64], l: &[f64], n: usize) -> f64 {
    let mut u = vec![0.0; n];
    let mut ds: f64 = 0.0_f64;
    let mut s: f64 = 0.0_f64;
    for i in 0..n {
        let mut v: f64 = d[i];
        for j in 0..i {
            v -= (l[((i * n) + j)] * u[j]);
        }
        u[i] = (v / l[((i * n) + i)]);
        ds += (u[i] * u[i]);
        s += (l[((i * n) + i)]).ln();
    }
    return ((-0.5_f64) * (((n as f64) * 1.8378770664093453_f64) + ((2.0_f64 * s) + ds)));
}

fn noise(t: usize, j: usize) -> f64 {
    return (((((73 * t) + (j * 31)) % 91) as f64) - 45.0_f64);
}

fn wrap(x: f64) -> f64 {
    if x >= 3.141592653589793_f64 {
        return (x - 6.283185307179586_f64);
    }
    if x < (-3.141592653589793_f64) {
        return (x + 6.283185307179586_f64);
    }
    return x;
}

fn radar_f(x: &[f64], y: &mut [f64]) {
    y[0] = (((0.997_f64 * x[0]) + (0.1_f64 * x[3])) + 0.12_f64);
    y[1] = (((0.997_f64 * x[1]) + (0.1_f64 * x[4])) + 0.04_f64);
    y[2] = (((0.997_f64 * x[2]) + (0.1_f64 * x[5])) + 0.025_f64);
    for i in 3..6 {
        y[i] = (0.96_f64 * x[i]);
    }
}

fn radar_h(x: &[f64], y: &mut [f64]) {
    let mut xy: f64 = ((x[0] * x[0]) + (x[1] * x[1]));
    y[0] = ((xy + (x[2] * x[2]))).sqrt();
    y[1] = (x[1]).atan2(x[0]);
    y[2] = (x[2]).atan2((xy).sqrt());
}

fn radar_fixture(ys: &mut [f64]) {
    let mut x = [30.0_f64, 11.0_f64, 7.0_f64, 0.28_f64, (-0.12_f64), 0.06_f64];
    let mut tmp = vec![0.0; 6];
    let mut obs = vec![0.0; 3];
    for t in 0..2000 {
        radar_f(&x[..], &mut tmp[..]);
        copy_span(&tmp[..], 0, &mut x[..], 0, 6);
        radar_h(&x[..], &mut obs[..]);
        ys[(3 * t)] = (obs[0] + (0.001_f64 * noise(t, 0)));
        ys[((3 * t) + 1)] = (obs[1] + (6e-05_f64 * noise(t, 1)));
        ys[((3 * t) + 2)] = (obs[2] + (6e-05_f64 * noise(t, 2)));
    }
}

fn rank(l: &mut [f64], x: &mut [f64], n: usize, sign: f64) {
    for j in 0..n {
        let mut a: f64 = x[j];
        if a != 0.0_f64 {
            let mut d: f64 = l[((j * n) + j)];
            let mut q: f64 = (d).hypot(a);
            if sign < 0.0_f64 {
                let mut mag: f64 = (a).abs();
                require(mag < d);
                q = (((d - mag)).sqrt() * ((d).sqrt() * ((1.0_f64 + (mag / d))).sqrt()));
            }
            let mut c: f64 = (d / q);
            let mut s: f64 = (a / q);
            l[((j * n) + j)] = q;
            for i in (j + 1)..n {
                let mut e: f64 = l[((i * n) + j)];
                l[((i * n) + j)] = ((c * e) + ((sign * s) * x[i]));
                x[i] = ((c * x[i]) - (s * e));
            }
        }
    }
}

fn qr(d: &[f64], rn: &[f64], l: &mut [f64], n: usize, p: usize, w: f64, w0: f64) {
    let mut rows: usize = (p + (2 * n));
    let mut a = vec![0.0; (rows * p)];
    for i in 0..p {
        for j in 0..p {
            a[((i * p) + j)] = rn[((j * p) + i)];
        }
    }
    let mut wt: f64 = (w).sqrt();
    for i in 0..((2 * n) * p) {
        a[((p * p) + i)] = (wt * d[(p + i)]);
    }
    let mut v = vec![0.0; rows];
    for j in 0..p {
        let mut h: f64 = 0.0_f64;
        for i in j..rows {
            h = (h).hypot(a[((i * p) + j)]);
        }
        let mut s: f64 = 1.0_f64;
        let mut u: f64 = a[((j * p) + j)];
        if u < 0.0_f64 {
            s = (-1.0_f64);
        }
        for i in j..rows {
            v[i] = (a[((i * p) + j)] / h);
        }
        v[j] += s;
        let mut tau: f64 = (1.0_f64 / (1.0_f64 + ((u).abs() / h)));
        for k in (j + 1)..p {
            let mut dot: f64 = 0.0_f64;
            for i in j..rows {
                dot += (a[((i * p) + k)] * v[i]);
            }
            for i in j..rows {
                a[((i * p) + k)] -= ((tau * dot) * v[i]);
            }
        }
        a[((j * p) + j)] = ((-s) * h);
    }
    let mut cv = vec![0.0; p];
    for i in 0..p {
        for j in 0..(i + 1) {
            let mut sign: f64 = 1.0_f64;
            if a[((j * p) + j)] < 0.0_f64 {
                sign = (-1.0_f64);
            }
            l[((i * p) + j)] = (sign * a[((j * p) + i)]);
        }
        cv[i] = (((w0).abs()).sqrt() * d[i]);
    }
    let mut sign0: f64 = 1.0_f64;
    if w0 < 0.0_f64 {
        sign0 = (-1.0_f64);
    }
    rank(&mut l[..], &mut cv[..], p, sign0);
}

fn udiff(a: f64, b: f64, mode: usize, j: usize) -> f64 {
    let mut d: f64 = (a - b);
    if mode == 1 && j > 0 {
        return wrap(d);
    }
    return d;
}

fn transform(mode: usize, x: &[f64], l: &[f64], rn: &[f64], mean: &mut [f64], root: &mut [f64], cross: &mut [f64], n: usize, p: usize) {
    let mut scale: f64 = (0.25_f64 * (n as f64));
    let mut gamma: f64 = (scale).sqrt();
    let mut w: f64 = (0.5_f64 / scale);
    let mut w0: f64 = (-0.25_f64);
    let mut a = vec![0.0; (((2 * n) + 1) * n)];
    let mut b = vec![0.0; (((2 * n) + 1) * p)];
    let mut cur = vec![0.0; n];
    let mut cy = vec![0.0; p];
    for i in 0..((2 * n) + 1) {
        if i == 0 {
            copy_span(&x[..], 0, &mut cur[..], 0, n);
        } else {
            let mut sign: f64 = gamma;
            if (i % 2) == 0 {
                sign = (-gamma);
            }
            for j in 0..n {
                cur[j] = (x[j] + (sign * l[((j * n) + ((i - 1) / 2))]));
            }
        }
        if mode == 0 {
            radar_f(&cur[..], &mut cy[..]);
        } else {
            radar_h(&cur[..], &mut cy[..]);
        }
        for j in 0..n {
            a[((i * n) + j)] = (cur[j] - x[j]);
        }
        copy_span(&cy[..], 0, &mut b[..], (i * p), p);
    }
    for j in 0..p {
        let mut z: f64 = 0.0_f64;
        for k in 0..n {
            let mut i: usize = (1 + (2 * k));
            z += (udiff(b[((i * p) + j)], b[j], mode, j) + udiff(b[(((i + 1) * p) + j)], b[j], mode, j));
        }
        mean[j] = (b[j] + (w * z));
    }
    for i in 0..((2 * n) + 1) {
        for j in 0..p {
            b[((i * p) + j)] = udiff(b[((i * p) + j)], mean[j], mode, j);
        }
    }
    qr(&b[..], &rn[..], &mut root[..], n, p, w, w0);
    for i in 0..n {
        for j in 0..p {
            let mut s: f64 = 0.0_f64;
            for k in 1..((2 * n) + 1) {
                s += (a[((k * n) + i)] * b[((k * p) + j)]);
            }
            cross[((i * p) + j)] = ((w * s) + (w0 * (a[i] * b[j])));
        }
    }
}

fn radar_work(ys: &[f64], out: &mut [f64]) {
    let mut x = [30.25_f64, 11.0_f64, 7.0_f64, 0.28_f64, (-0.12_f64), 0.06_f64];
    let mut l = vec![0.0; 36];
    ident(&mut l[..], 6, (0.2_f64).sqrt());
    let mut q = vec![0.0; 36];
    let mut r = vec![0.0; 9];
    ident(&mut q[..], 6, 0.02_f64);
    r[0] = 0.125_f64;
    r[4] = 0.005_f64;
    r[8] = 0.005_f64;
    let mut tx = vec![0.0; (2000 * 6)];
    let mut tl = vec![0.0; (2000 * 36)];
    let mut tp = vec![0.0; (2000 * 6)];
    let mut tr = vec![0.0; (2000 * 36)];
    let mut tc = vec![0.0; (2000 * 36)];
    let mut ll: f64 = 0.0_f64;
    let mut c: f64 = 0.0_f64;
    for t in 0..2000 {
        let mut xp = vec![0.0; 6];
        let mut lp = vec![0.0; 36];
        let mut cp = vec![0.0; 36];
        let mut y = vec![0.0; 3];
        let mut sy = vec![0.0; 9];
        let mut cross = vec![0.0; 18];
        let mut d = vec![0.0; 3];
        let mut gain = vec![0.0; 18];
        let mut u = vec![0.0; 18];
        let mut col = vec![0.0; 6];
        let mut shift = vec![0.0; 6];
        transform(0, &x[..], &l[..], &q[..], &mut xp[..], &mut lp[..], &mut cp[..], 6, 6);
        transform(1, &xp[..], &lp[..], &r[..], &mut y[..], &mut sy[..], &mut cross[..], 6, 3);
        for j in 0..3 {
            d[j] = udiff(ys[((3 * t) + j)], y[j], 1, j);
        }
        solve(&cross[..], &sy[..], &mut gain[..], 6, 3);
        mm(&gain[..], &d[..], &mut shift[..], 6, 3, 1, 0);
        mm(&gain[..], &sy[..], &mut u[..], 6, 3, 3, 0);
        for i in 0..6 {
            x[i] = (xp[i] + shift[i]);
        }
        copy_span(&lp[..], 0, &mut l[..], 0, 36);
        for j in 0..3 {
            for i in 0..6 {
                col[i] = u[((i * 3) + j)];
            }
            rank(&mut l[..], &mut col[..], 6, (-1.0_f64));
        }
        copy_span(&xp[..], 0, &mut tp[..], (6 * t), 6);
        copy_span(&lp[..], 0, &mut tr[..], (36 * t), 36);
        copy_span(&cp[..], 0, &mut tc[..], (36 * t), 36);
        copy_span(&x[..], 0, &mut tx[..], (6 * t), 6);
        copy_span(&l[..], 0, &mut tl[..], (36 * t), 36);
        let mut llinc: f64 = (likelihood(&d[..], &sy[..], 3) - c);
        let mut s: f64 = (ll + llinc);
        c = ((s - ll) - llinc);
        ll = s;
        out[0] += x[0];
        out[1] += (l[0] * l[0]);
    }
    out[2] = ll;
    let mut smooth = vec![0.0; (2000 * 6)];
    copy_span(&x[..], 0, &mut smooth[..], (1999 * 6), 6);
    for i in 0..1999 {
        let mut t: usize = (1998 - i);
        let mut xp = vec![0.0; 6];
        let mut lp = vec![0.0; 36];
        let mut cp = vec![0.0; 36];
        let mut lf = vec![0.0; 36];
        let mut dx = vec![0.0; 6];
        let mut shift = vec![0.0; 6];
        let mut gain = vec![0.0; 36];
        let mut pp = vec![0.0; 36];
        let mut ps = vec![0.0; 36];
        let mut pf = vec![0.0; 36];
        let mut tmp = vec![0.0; 36];
        let mut nc = vec![0.0; 36];
        copy_span(&tp[..], ((t + 1) * 6), &mut xp[..], 0, 6);
        copy_span(&tr[..], ((t + 1) * 36), &mut lp[..], 0, 36);
        copy_span(&tc[..], ((t + 1) * 36), &mut cp[..], 0, 36);
        copy_span(&tl[..], (t * 36), &mut lf[..], 0, 36);
        for j in 0..6 {
            dx[j] = (x[j] - xp[j]);
        }
        solve(&cp[..], &lp[..], &mut gain[..], 6, 6);
        mm(&gain[..], &dx[..], &mut shift[..], 6, 6, 1, 0);
        mm(&lp[..], &lp[..], &mut pp[..], 6, 6, 6, 1);
        mm(&l[..], &l[..], &mut ps[..], 6, 6, 6, 1);
        mm(&lf[..], &lf[..], &mut pf[..], 6, 6, 6, 1);
        for j in 0..36 {
            ps[j] -= pp[j];
        }
        mm(&gain[..], &ps[..], &mut tmp[..], 6, 6, 6, 0);
        mm(&tmp[..], &gain[..], &mut nc[..], 6, 6, 6, 1);
        for j in 0..36 {
            nc[j] += pf[j];
        }
        sym(&mut nc[..], 6);
        chol(&nc[..], &mut l[..], 6);
        for j in 0..6 {
            x[j] = (tx[((t * 6) + j)] + shift[j]);
        }
        copy_span(&x[..], 0, &mut smooth[..], (t * 6), 6);
    }
    for t in 0..2000 {
        out[3] += smooth[((t * 6) + 2)];
    }
}

fn pf_f(x: &[f64], z: &[f64], dst: &mut [f64]) {
    dst[0] = ((x[0] + (0.25_f64 * x[2])) + (0.045_f64 * z[0]));
    dst[1] = ((x[1] + (0.25_f64 * x[3])) + (0.045_f64 * z[1]));
    dst[2] = ((0.98_f64 * x[2]) + (0.025_f64 * z[2]));
    dst[3] = ((0.98_f64 * x[3]) + (0.025_f64 * z[3]));
}

fn pf_h(x: &[f64], y: &mut [f64]) {
    y[0] = (x[1]).atan2(x[0]);
    y[1] = ((x[1] - 3.0_f64)).atan2((x[0] - 24.0_f64));
}

fn pf_fixture(ys: &mut [f64], flat: &mut [f64]) {
    let mut x = [12.0_f64, (-4.0_f64), 0.12_f64, 0.18_f64];
    for i in 0..8000 {
        for j in 0..4 {
            flat[((4 * i) + j)] = (x[j] + (0.01_f64 * (((((29 * i) + (31 * j)) % 101) as f64) - 50.0_f64)));
        }
    }
    let mut z = vec![0.0; 4];
    let mut next = vec![0.0; 4];
    let mut out = vec![0.0; 2];
    for t in 0..100 {
        pf_f(&x[..], &z[..], &mut next[..]);
        copy_span(&next[..], 0, &mut x[..], 0, 4);
        pf_h(&x[..], &mut out[..]);
        for j in 0..2 {
            ys[((t * 2) + j)] = (out[j] + (0.0005_f64 * noise(t, j)));
        }
    }
}

fn pf_work(ys: &[f64], flat: &[f64], out: &mut [f64]) {
    let mut n: usize = 8000;
    let mut bank = vec![0.0; (n * 4)];
    let mut nxt = vec![0.0; (n * 4)];
    let mut lw = vec![0.0; n];
    let mut w = vec![0.0; n];
    let mut obs_log = vec![0.0; n];
    let mut z = vec![0.0; 4];
    let mut x = vec![0.0; 4];
    let mut y = vec![0.0; 2];
    let mut dst = vec![0.0; 4];
    let mut state: u64 = 7654;
    let mut uni: f64 = (-((n as f64)).ln());
    copy_span(&flat[..], 0, &mut bank[..], 0, (n * 4));
    for i in 0..n {
        lw[i] = uni;
    }
    for t in 0..100 {
        let mut peak: f64 = (-1e+300_f64);
        let mut anchor: f64 = (-1e+300_f64);
        for i in 0..n {
            for j in 0..4 {
                state = advance_rng(state);
                let mut u: f64 = (1.0_f64 - uniform(state));
                state = advance_rng(state);
                let mut v: f64 = (1.0_f64 - uniform(state));
                z[j] = ((((-2.0_f64) * (u).ln())).sqrt() * ((6.283185307179586_f64 * v)).cos());
            }
            copy_span(&bank[..], (i * 4), &mut x[..], 0, 4);
            pf_f(&x[..], &z[..], &mut dst[..]);
            copy_span(&dst[..], 0, &mut nxt[..], (4 * i), 4);
            pf_h(&dst[..], &mut y[..]);
            let mut e0: f64 = wrap((ys[(2 * t)] - y[0]));
            let mut e1: f64 = wrap((ys[((2 * t) + 1)] - y[1]));
            let mut d: f64 = (4.153587480698636_f64 - (200.0_f64 * ((e0 * e0) + (e1 * e1))));
            obs_log[i] = d;
            if d > anchor {
                anchor = d;
            }
        }
        for i in 0..n {
            lw[i] += (obs_log[i] - anchor);
            if lw[i] > peak {
                peak = lw[i];
            }
        }
        let mut total: f64 = 0.0_f64;
        let mut ss: f64 = 0.0_f64;
        let mut c: f64 = 0.0_f64;
        let mut cc: f64 = 0.0_f64;
        for j in 0..n {
            let mut i: usize = ((n - 1) - j);
            let mut d: f64 = ((lw[i] - peak)).exp();
            let mut a: f64 = (d - c);
            let mut aa: f64 = ((d * d) - cc);
            let mut v: f64 = (total + a);
            let mut vv: f64 = (ss + aa);
            c = ((v - total) - a);
            cc = ((vv - ss) - aa);
            total = v;
            ss = vv;
        }
        let mut lm: f64 = (total).ln();
        let mut ess: f64 = ((total * total) / ss);
        let mut mean = vec![0.0; 4];
        let mut cov = vec![0.0; 16];
        let mut mass: f64 = 0.0_f64;
        let mut cm: f64 = 0.0_f64;
        for i in 0..n {
            lw[i] = ((lw[i] - peak) - lm);
            let mut v: f64 = (lw[i]).exp();
            w[i] = v;
            let mut a: f64 = (v - cm);
            let mut s: f64 = (mass + a);
            cm = ((s - mass) - a);
            mass = s;
            for j in 0..4 {
                mean[j] += (v * nxt[((4 * i) + j)]);
            }
        }
        for i in 0..n {
            for j in 0..4 {
                let mut u: f64 = (w[i] * (nxt[((4 * i) + j)] - mean[j]));
                for k in 0..(j + 1) {
                    cov[((j * 4) + k)] += (u * (nxt[((4 * i) + k)] - mean[k]));
                    cov[((k * 4) + j)] = cov[((j * 4) + k)];
                }
            }
        }
        out[0] += mean[0];
        out[1] += cov[0];
        out[2] += (anchor + (peak + lm));
        out[3] += (ess / (n as f64));
        if ess < (0.65_f64 * (n as f64)) {
            state = advance_rng(state);
            let mut u: f64 = uniform(state);
            let mut pick: usize = 0;
            let mut edge: f64 = w[0];
            for i in 0..n {
                let mut pos: f64 = (mass * (((i as f64) + u) / (n as f64)));
                while (pick + 1) < n && pos >= edge {
                    pick += 1;
                    edge += w[pick];
                }
                copy_span(&nxt[..], (4 * pick), &mut bank[..], (4 * i), 4);
                lw[i] = uni;
            }
        } else {
            copy_span(&nxt[..], 0, &mut bank[..], 0, (n * 4));
        }
    }
}

fn imm_matrix(kind: usize, f: &mut [f64]) {
    for i in 0..25 {
        f[i] = 0.0_f64;
    }
    let mut a: f64 = 0.25_f64;
    let mut b: f64 = 0.0_f64;
    let mut s: f64 = 0.0_f64;
    let mut c: f64 = 1.0_f64;
    if kind == 2 {
        s = (0.045_f64).sin();
        c = (0.045_f64).cos();
        a = (s / 0.18_f64);
        b = ((1.0_f64 - c) / 0.18_f64);
    }
    f[0] = 1.0_f64;
    f[6] = 1.0_f64;
    f[2] = a;
    f[3] = (-b);
    f[7] = b;
    f[8] = a;
    f[12] = c;
    f[13] = (-s);
    f[17] = s;
    f[18] = c;
    f[24] = 0.98_f64;
    if kind == 1 {
        f[4] = 0.03125_f64;
        f[9] = 0.015625_f64;
        f[14] = 0.25_f64;
        f[19] = 0.125_f64;
        f[24] = 0.998_f64;
    }
}

fn imm_fixture(ys: &mut [f64], mats: &mut [f64]) {
    let mut f = vec![0.0; 25];
    for i in 0..3 {
        imm_matrix(i, &mut f[..]);
        copy_span(&f[..], 0, &mut mats[..], (i * 25), 25);
    }
    let mut x = [12.0_f64, (-4.0_f64), 0.8_f64, 0.35_f64, 0.08_f64];
    let mut q = vec![0.0; 5];
    for t in 0..2000 {
        let mut j: usize = ((t % 180) / 60);
        copy_span(&mats[..], (j * 25), &mut f[..], 0, 25);
        mm(&f[..], &x[..], &mut q[..], 5, 5, 1, 0);
        copy_span(&q[..], 0, &mut x[..], 0, 5);
        for i in 0..2 {
            ys[((2 * t) + i)] = (x[i] + (0.002_f64 * noise(t, i)));
        }
    }
}

fn ekf(f: &[f64], x: &[f64], p: &[f64], ll: &mut [f64], y: &[f64], post: &mut [f64], cov: &mut [f64]) {
    let mut xp = vec![0.0; 5];
    let mut w = vec![0.0; 25];
    let mut pp = vec![0.0; 25];
    let mut cm = vec![0.0; 10];
    let mut s = vec![0.0; 4];
    let mut sl = vec![0.0; 4];
    let mut j = vec![0.0; 10];
    let mut d = vec![0.0; 2];
    let mut v = vec![0.0; 5];
    let mut a = vec![0.0; 25];
    mm(&f[..], &x[..], &mut xp[..], 5, 5, 1, 0);
    mm(&f[..], &p[..], &mut w[..], 5, 5, 5, 0);
    mm(&w[..], &f[..], &mut pp[..], 5, 5, 5, 1);
    for i in 0..5 {
        pp[(i * 6)] += 0.0004_f64;
    }
    sym(&mut pp[..], 5);
    for i in 0..5 {
        for k in 0..2 {
            cm[((i * 2) + k)] = pp[((i * 5) + k)];
        }
    }
    s[0] = (pp[0] + 0.04_f64);
    s[1] = pp[1];
    s[2] = pp[5];
    s[3] = (pp[6] + 0.04_f64);
    chol(&s[..], &mut sl[..], 2);
    d[0] = (y[0] - xp[0]);
    d[1] = (y[1] - xp[1]);
    solve(&cm[..], &sl[..], &mut j[..], 5, 2);
    mm(&j[..], &d[..], &mut v[..], 5, 2, 1, 0);
    for i in 0..5 {
        post[i] = (xp[i] + v[i]);
        a[(i * 5)] = (-j[(i * 2)]);
        a[((i * 5) + 1)] = (-j[((i * 2) + 1)]);
        a[(i * 6)] += 1.0_f64;
        cm[(i * 2)] = (j[(i * 2)] * 0.04_f64);
        cm[((i * 2) + 1)] = (j[((i * 2) + 1)] * 0.04_f64);
    }
    mm(&a[..], &pp[..], &mut w[..], 5, 5, 5, 0);
    mm(&w[..], &a[..], &mut cov[..], 5, 5, 5, 1);
    mm(&cm[..], &j[..], &mut w[..], 5, 2, 5, 1);
    for i in 0..25 {
        cov[i] += w[i];
    }
    sym(&mut cov[..], 5);
    ll[0] = likelihood(&d[..], &sl[..], 2);
}

fn mix(xs: &[f64], ps: &[f64], w: &[f64], x: &mut [f64], p: &mut [f64]) {
    for j in 0..5 {
        let mut s: f64 = 0.0_f64;
        for i in 0..3 {
            s += (w[i] * xs[((i * 5) + j)]);
        }
        x[j] = s;
    }
    for j in 0..5 {
        for k in 0..(j + 1) {
            let mut v: f64 = 0.0_f64;
            for i in 0..3 {
                let mut dx: f64 = (xs[((i * 5) + j)] - x[j]);
                let mut dy: f64 = (xs[((i * 5) + k)] - x[k]);
                v += ((w[i] * ps[(((i * 25) + (j * 5)) + k)]) + ((w[i] * dx) * dy));
            }
            p[((j * 5) + k)] = v;
            p[((k * 5) + j)] = v;
        }
    }
}

fn lse(a: &[f64], out: &mut [f64], n: usize) -> f64 {
    let mut peak: f64 = a[0];
    for i in 1..n {
        if a[i] > peak {
            peak = a[i];
        }
    }
    let mut s: f64 = 0.0_f64;
    for i in 0..n {
        s += ((a[i] - peak)).exp();
    }
    let mut z: f64 = (s).ln();
    for i in 0..n {
        out[i] = ((a[i] - peak) - z);
    }
    return (peak + z);
}

fn imm_work(ys: &[f64], mats: &[f64], out: &mut [f64]) {
    let mut x = [12.0_f64, (-4.0_f64), 0.8_f64, 0.35_f64, 0.08_f64];
    let mut states = vec![0.0; 15];
    let mut covs = vec![0.0; 75];
    let mut logmu = vec![0.0; 3];
    let mut markov = vec![0.0; 9];
    for i in 0..3 {
        copy_span(&x[..], 0, &mut states[..], (5 * i), 5);
        logmu[i] = ((1.0_f64 / 3.0_f64)).ln();
        for j in 0..5 {
            covs[((25 * i) + (6 * j))] = 0.1_f64;
        }
        for j in 0..3 {
            let mut v: f64 = 0.004_f64;
            if i == j {
                v = 0.992_f64;
            }
            markov[((i * 3) + j)] = (v).ln();
        }
    }
    for t in 0..2000 {
        let mut projected = vec![0.0; 3];
        let mut ll = vec![0.0; 3];
        let mut post = vec![0.0; 15];
        let mut cv = vec![0.0; 75];
        let mut input = vec![0.0; 3];
        let mut ln = vec![0.0; 3];
        let mut w = vec![0.0; 3];
        let mut f = vec![0.0; 25];
        let mut y = vec![0.0; 2];
        let mut pm = vec![0.0; 25];
        let mut px = vec![0.0; 5];
        let mut upd = vec![0.0; 5];
        let mut pc = vec![0.0; 25];
        let mut one = vec![0.0; 1];
        copy_span(&ys[..], (2 * t), &mut y[..], 0, 2);
        let mut top: f64 = (-1e+300_f64);
        for k in 0..3 {
            for j in 0..3 {
                input[j] = (logmu[j] + markov[((j * 3) + k)]);
            }
            projected[k] = lse(&input[..], &mut ln[..], 3);
            for j in 0..3 {
                w[j] = (ln[j]).exp();
            }
            mix(&states[..], &covs[..], &w[..], &mut px[..], &mut pm[..]);
            copy_span(&mats[..], (25 * k), &mut f[..], 0, 25);
            ekf(&f[..], &px[..], &pm[..], &mut one[..], &y[..], &mut upd[..], &mut pc[..]);
            copy_span(&upd[..], 0, &mut post[..], (5 * k), 5);
            copy_span(&pc[..], 0, &mut cv[..], (25 * k), 25);
            ll[k] = one[0];
            if ll[k] > top {
                top = ll[k];
            }
        }
        for i in 0..3 {
            input[i] = (projected[i] + (ll[i] - top));
        }
        out[2] += (top + lse(&input[..], &mut logmu[..], 3));
        for i in 0..3 {
            w[i] = (logmu[i]).exp();
        }
        mix(&post[..], &cv[..], &w[..], &mut px[..], &mut pm[..]);
        copy_span(&post[..], 0, &mut states[..], 0, 15);
        copy_span(&cv[..], 0, &mut covs[..], 0, 75);
        out[0] += px[0];
        out[1] += pm[0];
        out[3] += w[2];
    }
}

fn main() {
    let mode = std::env::args().nth(1).expect("expected ukf, pf or imm");
    let mut data = vec![0.0; 6000];
    let mut config = vec![0.0; 32000];
    match mode.as_str() {
        "ukf" => radar_fixture(&mut data),
        "pf" => pf_fixture(&mut data, &mut config),
        "imm" => imm_fixture(&mut data, &mut config),
        _ => panic!("expected ukf, pf or imm"),
    }
    let run = |v: &mut [f64]| match mode.as_str() {
        "ukf" => radar_work(&data, v),
        "pf" => pf_work(&data, &config, v),
        _ => imm_work(&data, &config, v),
    };
    let mut warm = [0.0; 4];
    let mut result = [0.0; 4];
    run(&mut warm);
    let start = Instant::now();
    run(&mut result);
    let elapsed = start.elapsed().as_secs_f64() * 1000.0;
    let quant = |a: [f64; 4]| a.map(|x| (x * 100000.0).round() as i64);
    let q = quant(result);
    assert_eq!(q, quant(warm));
    println!("CHECK {}:{}:{}:{} {:.9}", q[0], q[1], q[2], q[3], elapsed);
}
