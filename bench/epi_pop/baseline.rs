//! Scalar Rust algorithms matched to baseline.py.
#![allow(unused_assignments, unused_mut, unused_parens, unused_variables)]
use std::time::Instant;

fn sumv(v_v: &[f64], n_i: usize) -> f64 {
    let mut total: f64 = 0.0;
    for i_i in 0..n_i {
        total += v_v[i_i];
    }
    return total;
}

fn force(matrix_v: &[f64], state_v: &[f64], row_i: usize, n_i: usize) -> f64 {
    let mut s: f64 = 0.0;
    let mut c: f64 = 0.0;
    for j_i in 0..n_i {
        let mut u: f64 = ((matrix_v[((row_i * n_i) + j_i)] * state_v[j_i]) - c);
        let mut z: f64 = (s + u);
        c = ((z - s) - u);
        s = z;
    }
    return s;
}

fn seirs_rhs(y_v: &[f64], b: f64, k_o: &mut [f64], i_i: usize) {
    let mut inf: f64 = (b * (y_v[0] * y_v[2]));
    let mut reach: f64 = (0.35 * y_v[1]);
    let mut back: f64 = (0.05 * y_v[3]);
    let mut recover: f64 = (0.17 * y_v[2]);
    k_o[i_i] = (back - inf);
    k_o[(i_i + 1)] = (inf - reach);
    k_o[(i_i + 2)] = (reach - recover);
    k_o[(i_i + 3)] = (recover - back);
}

fn seirs(beta: f64, seed: f64) -> f64 {
    let mut tableau_v: [f64; 42] = [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, (1.0 / 5.0), 0.0, 0.0, 0.0, 0.0, 0.0, (3.0 / 40.0), (9.0 / 40.0), 0.0, 0.0, 0.0, 0.0, (44.0 / 45.0), ((-56.0) / 15.0), (32.0 / 9.0), 0.0, 0.0, 0.0, (19372.0 / 6561.0), ((-25360.0) / 2187.0), (64448.0 / 6561.0), ((-212.0) / 729.0), 0.0, 0.0, (9017.0 / 3168.0), ((-355.0) / 33.0), (46732.0 / 5247.0), (49.0 / 176.0), ((-5103.0) / 18656.0), 0.0, (35.0 / 384.0), 0.0, (500.0 / 1113.0), (125.0 / 192.0), ((-2187.0) / 6784.0), (11.0 / 84.0)];
    let mut err_v: [f64; 7] = [((-71.0) / 57600.0), 0.0, (71.0 / 16695.0), ((-71.0) / 1920.0), (17253.0 / 339200.0), ((-22.0) / 525.0), (1.0 / 40.0)];
    let mut y_v: [f64; 4] = [(1.0 - seed), 0.0, seed, 0.0];
    let mut k_v = [0.0_f64; 28];
    let mut tmp_v = [0.0_f64; 4];
    let mut scale_v = [0.0_f64; 4];
    seirs_rhs(&y_v, beta, &mut k_v, 0);
    let mut d0: f64 = 0.0;
    let mut d1: f64 = 0.0;
    for j_i in 0..4 {
        scale_v[j_i] = (2e-16 + (4e-14 * y_v[j_i]));
        let mut q: f64 = (y_v[j_i] / scale_v[j_i]);
        let mut r: f64 = (k_v[j_i] / scale_v[j_i]);
        d0 += (q * q);
        d1 += (r * r);
    }
    d0 = f64::sqrt((d0 * 0.25));
    d1 = f64::sqrt((d1 * 0.25));
    let mut h: f64 = f64::min(24.0, ((0.01 * d0) / d1));
    for j_i in 0..4 {
        tmp_v[j_i] = (y_v[j_i] + (h * k_v[j_i]));
    }
    seirs_rhs(&tmp_v, beta, &mut k_v, 4);
    let mut d2: f64 = 0.0;
    for j_i in 0..4 {
        let mut q: f64 = ((k_v[(4 + j_i)] - k_v[j_i]) / scale_v[j_i]);
        d2 += (q * q);
    }
    d2 = (f64::sqrt((d2 * 0.25)) / h);
    h = f64::min(f64::min((100.0 * h), f64::powf((0.01 / f64::max(d1, d2)), 0.2)), 24.0);
    let mut t: f64 = 0.0;
    let mut rejected_i: usize = 0;
    while t < 24.0 {
        let mut tn: f64 = f64::min((t + h), 24.0);
        h = (tn - t);
        for i_i in 1..7 {
            for j_i in 0..4 {
                let mut s: f64 = 0.0;
                for k_i in 0..i_i {
                    s += (tableau_v[((i_i * 6) + k_i)] * k_v[((k_i * 4) + j_i)]);
                }
                tmp_v[j_i] = (y_v[j_i] + (h * s));
            }
            seirs_rhs(&tmp_v, beta, &mut k_v, (i_i * 4));
        }
        let mut error: f64 = 0.0;
        for j_i in 0..4 {
            let mut term: f64 = 0.0;
            for k_i in 0..7 {
                term += (err_v[k_i] * k_v[((k_i * 4) + j_i)]);
            }
            let mut q: f64 = ((h * term) / (2e-16 + (4e-14 * f64::max(f64::abs(y_v[j_i]), f64::abs(tmp_v[j_i])))));
            error += (q * q);
        }
        error = f64::sqrt((error * 0.25));
        let mut fac: f64 = 10.0;
        if error > 0.0 {
            fac = (0.9 * f64::powf(error, (-0.2)));
        }
        if error < 1.0 {
            t = tn;
            fac = f64::min(10.0, fac);
            if rejected_i != 0 {
                fac = f64::min(1.0, fac);
            }
            rejected_i = 0;
            for j_i in 0..4 {
                y_v[j_i] = tmp_v[j_i];
                k_v[j_i] = k_v[(24 + j_i)];
            }
        } else {
            rejected_i = 1;
            fac = f64::max(0.2, fac);
        }
        h *= fac;
    }
    return ((((y_v[0] + (y_v[1] * 0.5)) + (y_v[2] * 0.25)) + (y_v[3] * 0.125)) / sumv(&y_v, 4));
}

fn ngm(id_i: usize) -> f64 {
    let mut a_v = [0.0_f64; 256];
    let mut v_v = [0.0_f64; 16];
    let mut w_v = [0.0_f64; 16];
    let mut attack_v = [0.0_f64; 16];
    let mut amax: f64 = 0.0;
    for i_i in 0..16 {
        for j_i in 0..16 {
            let mut entry: f64 = (((14 + ((((19 * i_i) + (13 * j_i)) + id_i) % 17)) as f64) / 128.0);
            a_v[((16 * i_i) + j_i)] = entry;
            amax = f64::max(amax, entry);
        }
        v_v[i_i] = 0.0625;
    }
    let mut scale_v = [0.0_f64; 256];
    for j_i in 0..256 {
        scale_v[j_i] = (a_v[j_i] / amax);
    }
    let mut rho: f64 = 0.0;
    for it_i in 0..512 {
        for i_i in 0..16 {
            w_v[i_i] = force(&scale_v, &v_v, i_i, 16);
        }
        rho = sumv(&w_v, 16);
        let mut res: f64 = 0.0;
        for i_i in 0..16 {
            res = f64::max(res, f64::abs((w_v[i_i] - (rho * v_v[i_i]))));
        }
        if res <= (5e-16 * rho) {
            break;
        }
        let mut den: f64 = (sumv(&v_v, 16) + rho);
        for i_i in 0..16 {
            v_v[i_i] = ((v_v[i_i] + w_v[i_i]) / den);
        }
    }
    for i_i in 0..16 {
        v_v[i_i] = 0.0;
    }
    for it2_i in 0..512 {
        for i_i in 0..16 {
            let mut seed: f64 = (((8 + (i_i % 3)) as f64) / 1024.0);
            attack_v[i_i] = (seed + ((1.0 - seed) * (-f64::exp_m1((-v_v[i_i])))));
        }
        let mut changed_i: usize = 0;
        for i_i in 0..16 {
            w_v[i_i] = force(&a_v, &attack_v, i_i, 16);
            let mut old: f64 = (-f64::exp_m1((-v_v[i_i])));
            let mut new: f64 = (-f64::exp_m1((-w_v[i_i])));
            if f64::abs((old - new)) > (4e-16 * new) {
                changed_i = 1;
            }
            v_v[i_i] = w_v[i_i];
        }
        if changed_i == 0 {
            break;
        }
    }
    let mut size: f64 = 0.0;
    for i_i in 0..16 {
        size += ((1.0 - (((8 + (i_i % 3)) as f64) / 1024.0)) * f64::exp((-v_v[i_i])));
    }
    return (((rho * amax) + size) + seirs((0.45 + (((id_i % 31) as f64) / 128.0)), (((8 + (id_i % 7)) as f64) / 1024.0)));
}

fn birthsum(w_v: &[f64], x: f64) -> f64 {
    let mut s: f64 = 0.0;
    let mut c: f64 = 0.0;
    for j_i in 0..32 {
        let mut v: f64 = (f64::exp((w_v[j_i] - (((j_i + 1) as f64) * x))) - c);
        let mut z: f64 = (s + v);
        c = ((z - s) - v);
        s = z;
    }
    return s;
}

fn leslie(id_i: usize) -> f64 {
    let mut f_v = [0.0_f64; 32];
    let mut surv_v = [0.0_f64; 31];
    let mut birth_v = [0.0_f64; 32];
    let mut left_v = [0.0_f64; 32];
    let mut wl_v = [0.0_f64; 32];
    let mut stable_v = [0.0_f64; 32];
    let mut right_v = [0.0_f64; 32];
    let mut sens_v = [0.0_f64; 1024];
    let mut elast_v = [0.0_f64; 1024];
    let mut rows_v = [0.0_f64; 3232];
    let mut loglife: f64 = 0.0;
    let mut life: f64 = 1.0;
    let mut net: f64 = 0.0;
    let mut correction: f64 = 0.0;
    let mut lo: f64 = (-1e+300);
    for j_i in 0..32 {
        f_v[j_i] = (((1 + (((j_i * 7) + (id_i % 31)) % 13)) as f64) / 64.0);
        right_v[j_i] = loglife;
        birth_v[j_i] = (f64::ln(f_v[j_i]) + loglife);
        lo = f64::max(lo, (birth_v[j_i] / ((j_i + 1) as f64)));
        let mut a: f64 = ((life * f_v[j_i]) - correction);
        let mut sn: f64 = (net + a);
        correction = ((sn - net) - a);
        net = sn;
        if j_i < 31 {
            surv_v[j_i] = (((102 + ((j_i + id_i) % 15)) as f64) / 128.0);
            loglife += f64::ln(surv_v[j_i]);
            life *= surv_v[j_i];
        }
        rows_v[j_i] = (((1 + ((id_i + j_i) % 31)) as f64) / 16.0);
    }
    let mut hi: f64 = (lo + f64::ln(32.0));
    let mut x: f64 = 0.0;
    for k_i in 0..110 {
        x = (lo + (0.5 * (hi - lo)));
        let mut y: f64 = birthsum(&birth_v, x);
        if (x == lo) || (x == hi) || (y == 1.0) {
            break;
        }
        if y > 1.0 {
            lo = x;
        } else {
            hi = x;
        }
    }
    let mut lam: f64 = f64::exp(x);
    let mut ws: f64 = (-1e+300);
    let mut ls: f64 = (-1e+300);
    let mut last: f64 = (-1e+300);
    let mut mass: f64 = 0.0;
    let mut den: f64 = 0.0;
    for j_i in 0..32 {
        let mut i_i: usize = (31 - j_i);
        let mut y: f64 = f64::ln(f_v[i_i]);
        if i_i < 31 {
            let mut z: f64 = (f64::ln(surv_v[i_i]) + last);
            let mut mx: f64 = f64::max(y, z);
            y = (mx + f64::ln((1.0 + f64::exp((f64::min(y, z) - mx)))));
        }
        last = (y - x);
        left_v[i_i] = last;
        ls = f64::max(ls, last);
        right_v[j_i] -= ((j_i as f64) * x);
        ws = f64::max(ws, right_v[j_i]);
        let mut w: f64 = f64::exp((birth_v[j_i] - (((j_i + 1) as f64) * x)));
        mass += w;
        den += (((j_i + 1) as f64) * w);
    }
    let mut scaled_v = [0.0_f64; 32];
    let mut age: f64 = 0.0;
    for j_i in 0..32 {
        scaled_v[j_i] = f64::exp((right_v[j_i] - ws));
        age += scaled_v[j_i];
        wl_v[j_i] = f64::exp((left_v[j_i] - ls));
    }
    let mut h: f64 = 0.0;
    let mut a: f64 = (ws + f64::ln(age));
    let mut pairing: f64 = 0.0;
    correction = 0.0;
    for j_i in 0..32 {
        let mut term: f64 = ((wl_v[j_i] * scaled_v[j_i]) - correction);
        let mut nxt: f64 = (pairing + term);
        correction = ((nxt - pairing) - term);
        pairing = nxt;
    }
    for j_i in 0..32 {
        stable_v[j_i] = f64::exp((right_v[j_i] - a));
        let mut i_i: usize = (31 - j_i);
        let mut f: f64 = (f64::exp((birth_v[i_i] - (((i_i + 1) as f64) * x))) / den);
        elast_v[i_i] = f;
        if i_i < 31 {
            elast_v[(((i_i + 1) * 32) + i_i)] = h;
        }
        h += f;
        let mut factor: f64 = (wl_v[j_i] / pairing);
        for z_i in 0..32 {
            sens_v[((j_i * 32) + z_i)] = (factor * scaled_v[z_i]);
        }
    }
    for i_i in 0..100 {
        let mut s: f64 = 0.0;
        let mut c: f64 = 0.0;
        for j_i in 0..32 {
            let mut v: f64 = ((f_v[j_i] * rows_v[((i_i * 32) + j_i)]) - c);
            let mut z: f64 = (s + v);
            c = ((z - s) - v);
            s = z;
            if j_i < 31 {
                rows_v[((((i_i + 1) * 32) + j_i) + 1)] = (rows_v[((i_i * 32) + j_i)] * surv_v[j_i]);
            }
        }
        rows_v[((i_i + 1) * 32)] = s;
    }
    return (((((((lam + net) + (den / mass)) + sumv(&stable_v, 32)) + (sumv(&wl_v, 32) / 32.0)) + (sumv(&sens_v, 1024) / 1024.0)) + sumv(&elast_v, 1024)) + (sumv(&rows_v, 3232) / 3232.0));
}

fn gamma_tail(a: f64, x: f64, high_i: usize) -> f64 {
    let mut shift: f64 = (x - a);
    let mut delta: f64 = (shift / a);
    let mut dev: f64 = ((a * f64::ln_1p(delta)) - shift);
    let mut u: f64 = (1.0 / a);
    let mut v: f64 = (u * u);
    let mut rem: f64 = (u * ((1.0 / 12.0) + (v * (((-1.0) / 360.0) + (v * ((1.0 / 1260.0) + (v * (((-1.0) / 1680.0) + (v * ((1.0 / 1188.0) + (v * (((-691.0) / 360360.0) + (v * ((1.0 / 156.0) - ((v * 3617.0) / 122400.0)))))))))))))));
    if x < (a + 1.0) {
        let mut s: f64 = 1.0;
        let mut term: f64 = 1.0;
        for k_i in 1..20000 {
            term *= (x / (a + (k_i as f64)));
            s += term;
            if term <= (s * 2.2e-16) {
                break;
            }
        }
        let mut p: f64 = f64::min(1.0, f64::exp((((dev - (0.5 * f64::ln(a))) - (0.9189385332046728 + rem)) + f64::ln(s))));
        if high_i != 0 {
            return (1.0 - p);
        }
        return p;
    }
    let mut b: f64 = (shift + 1.0);
    let mut c: f64 = 1e+300;
    let mut d: f64 = (1.0 / b);
    let mut h: f64 = d;
    for k_i in 1..20000 {
        let mut k: f64 = (k_i as f64);
        let mut an: f64 = (k * (a - k));
        b += 2.0;
        d = (1.0 / (b + (an * d)));
        c = (b + (an / c));
        let mut f: f64 = (c * d);
        h *= f;
        if f64::abs((f - 1.0)) < 8e-16 {
            break;
        }
    }
    let mut q: f64 = f64::min(1.0, f64::exp((((dev + (0.5 * f64::ln(a))) - (0.9189385332046728 + rem)) + f64::ln(h))));
    if high_i != 0 {
        return q;
    }
    return (1.0 - q);
}

fn qgamma(a: f64, p: f64, high_i: usize) -> f64 {
    let mut lo: f64 = 0.0;
    let mut hi: f64 = a;
    while (gamma_tail(a, hi, high_i) < p) == (high_i == 0) {
        lo = hi;
        hi *= 2.0;
    }
    let mut x: f64 = 0.0;
    for j_i in 0..1100 {
        x = (lo + (0.5 * (hi - lo)));
        let mut fx: f64 = gamma_tail(a, x, high_i);
        if (x == lo) || (x == hi) || (fx == p) {
            break;
        }
        if (fx < p) == (high_i == 0) {
            lo = x;
        } else {
            hi = x;
        }
    }
    return x;
}

fn renew(id_i: usize) -> f64 {
    let mut inc_v = [0.0_f64; 365];
    let mut lam_v = [0.0_f64; 365];
    let mut weights_v: [f64; 4] = [0.125, 0.25, 0.5, 0.125];
    for j_i in 0..365 {
        inc_v[j_i] = (((1 + (((13 * j_i) + (id_i * 7)) % 37)) as f64) / 16.0);
        let mut s: f64 = 0.0;
        let mut c: f64 = 0.0;
        for k_i in 0..usize::min(j_i, 4) {
            let mut y: f64 = ((inc_v[(j_i - (k_i + 1))] * weights_v[k_i]) - c);
            let mut z: f64 = (s + y);
            c = ((z - s) - y);
            s = z;
        }
        lam_v[j_i] = s;
    }
    let mut total: f64 = 0.0;
    for j_i in 1..16 {
        let mut a: f64 = 2.0;
        let mut b: f64 = 1.0;
        let mut ac: f64 = 0.0;
        let mut bc: f64 = 0.0;
        for k_i in j_i..(j_i + 350) {
            let mut u: f64 = (inc_v[k_i] - ac);
            let mut v: f64 = (lam_v[k_i] - bc);
            let mut sa: f64 = (a + u);
            let mut sb: f64 = (b + v);
            ac = ((sa - a) - u);
            bc = ((sb - b) - v);
            a = sa;
            b = sb;
        }
        total += ((((((a + b) + (a / b)) + (f64::sqrt(a) / b)) + (qgamma(a, 0.025, 0) / b)) + (qgamma(a, 0.5, 0) / b)) + (qgamma(a, (1.0 - 0.975), 1) / b));
    }
    return (total / 10000.0);
}

fn extinct(id_i: usize) -> f64 {
    let mut mean: f64 = (1.5 + (((id_i % 71) as f64) / 16.0));
    let mut k: f64 = (0.25 + (((id_i % 33) as f64) / 8.0));
    if k == 1.0 {
        return (1.0 / mean);
    }
    let mut lo: f64 = 0.0;
    let mut hi: f64 = 1.0;
    let mut u: f64 = 0.5;
    let mut dep: f64 = 0.0;
    for j_i in 0..1150 {
        u = (lo + (0.5 * (hi - lo)));
        dep = (k * f64::ln_1p(((mean * u) / k)));
        if (u == lo) || (u == hi) {
            break;
        }
        if dep > (-f64::ln_1p((-u))) {
            lo = u;
        } else {
            hi = u;
        }
    }
    return f64::exp((-dep));
}

fn main() {
    let (mut warm, mut a, mut b, mut c) = (0.0, 0.0, 0.0, 0.0);
    for i in 0..500 { warm += ngm(i) + leslie(i) + renew(i) + extinct(i); }
    assert!(warm > 0.0);
    let t = Instant::now();
    for i in 0..500 { a += ngm(i); }
    let ta = t.elapsed().as_nanos();
    let t = Instant::now();
    for i in 0..5000 { b += leslie(i); }
    let tb = t.elapsed().as_nanos();
    let t = Instant::now();
    for i in 0..1000 { c += renew(i); }
    for i in 0..20000 { c += extinct(i); }
    let tc = t.elapsed().as_nanos();
    println!("{ta} {tb} {tc} {} {} {}", (a * 1e6_f64 + 0.5) as u64,
             (b * 1e6_f64 + 0.5) as u64, (c * 1e6_f64 + 0.5) as u64);
}
