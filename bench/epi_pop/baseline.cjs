// Scalar Node algorithms matched to baseline.py. Each array site reuses a typed buffer.
"use strict";
const buffers = [];
function scratch(site, n) {
    const a = buffers[site] || (buffers[site] = new Float64Array(n));
    return a.fill(0);
}

function sumv(v_v, n_i) {
    let total = 0.0;
    for (let i_i = 0; i_i < n_i; ++i_i) {
        total += v_v[i_i];
    }
    return total;
}

function force(matrix_v, state_v, row_i, n_i) {
    let s = 0.0;
    let c = 0.0;
    for (let j_i = 0; j_i < n_i; ++j_i) {
        let u = ((matrix_v[((row_i * n_i) + j_i)] * state_v[j_i]) - c);
        let z = (s + u);
        c = ((z - s) - u);
        s = z;
    }
    return s;
}

function seirs_rhs(y_v, b, k_o, i_i) {
    let inf = (b * (y_v[0] * y_v[2]));
    let reach = (0.35 * y_v[1]);
    let back = (0.05 * y_v[3]);
    let recover = (0.17 * y_v[2]);
    k_o[i_i] = (back - inf);
    k_o[(i_i + 1)] = (inf - reach);
    k_o[(i_i + 2)] = (reach - recover);
    k_o[(i_i + 3)] = (recover - back);
}

function seirs(beta, seed) {
    const tableau_v = scratch(0, 42);
    tableau_v[6] = (1.0 / 5.0);
    tableau_v[12] = (3.0 / 40.0);
    tableau_v[13] = (9.0 / 40.0);
    tableau_v[18] = (44.0 / 45.0);
    tableau_v[19] = ((-56.0) / 15.0);
    tableau_v[20] = (32.0 / 9.0);
    tableau_v[24] = (19372.0 / 6561.0);
    tableau_v[25] = ((-25360.0) / 2187.0);
    tableau_v[26] = (64448.0 / 6561.0);
    tableau_v[27] = ((-212.0) / 729.0);
    tableau_v[30] = (9017.0 / 3168.0);
    tableau_v[31] = ((-355.0) / 33.0);
    tableau_v[32] = (46732.0 / 5247.0);
    tableau_v[33] = (49.0 / 176.0);
    tableau_v[34] = ((-5103.0) / 18656.0);
    tableau_v[36] = (35.0 / 384.0);
    tableau_v[38] = (500.0 / 1113.0);
    tableau_v[39] = (125.0 / 192.0);
    tableau_v[40] = ((-2187.0) / 6784.0);
    tableau_v[41] = (11.0 / 84.0);
    const err_v = scratch(1, 7);
    err_v[0] = ((-71.0) / 57600.0);
    err_v[2] = (71.0 / 16695.0);
    err_v[3] = ((-71.0) / 1920.0);
    err_v[4] = (17253.0 / 339200.0);
    err_v[5] = ((-22.0) / 525.0);
    err_v[6] = (1.0 / 40.0);
    const y_v = scratch(2, 4);
    y_v[0] = (1.0 - seed);
    y_v[2] = seed;
    const k_v = scratch(3, 28);
    const tmp_v = scratch(4, 4);
    const scale_v = scratch(5, 4);
    seirs_rhs(y_v, beta, k_v, 0);
    let d0 = 0.0;
    let d1 = 0.0;
    for (let j_i = 0; j_i < 4; ++j_i) {
        scale_v[j_i] = (2e-16 + (4e-14 * y_v[j_i]));
        let q = (y_v[j_i] / scale_v[j_i]);
        let r = (k_v[j_i] / scale_v[j_i]);
        d0 += (q * q);
        d1 += (r * r);
    }
    d0 = Math.sqrt((d0 * 0.25));
    d1 = Math.sqrt((d1 * 0.25));
    let h = Math.min(24.0, ((0.01 * d0) / d1));
    for (let j_i = 0; j_i < 4; ++j_i) {
        tmp_v[j_i] = (y_v[j_i] + (h * k_v[j_i]));
    }
    seirs_rhs(tmp_v, beta, k_v, 4);
    let d2 = 0.0;
    for (let j_i = 0; j_i < 4; ++j_i) {
        let q = ((k_v[(4 + j_i)] - k_v[j_i]) / scale_v[j_i]);
        d2 += (q * q);
    }
    d2 = (Math.sqrt((d2 * 0.25)) / h);
    h = Math.min(Math.min((100.0 * h), Math.pow((0.01 / Math.max(d1, d2)), 0.2)), 24.0);
    let t = 0.0;
    let rejected_i = 0;
    while (t < 24.0) {
        let tn = Math.min((t + h), 24.0);
        h = (tn - t);
        for (let i_i = 1; i_i < 7; ++i_i) {
            for (let j_i = 0; j_i < 4; ++j_i) {
                let s = 0.0;
                for (let k_i = 0; k_i < i_i; ++k_i) {
                    s += (tableau_v[((i_i * 6) + k_i)] * k_v[((k_i * 4) + j_i)]);
                }
                tmp_v[j_i] = (y_v[j_i] + (h * s));
            }
            seirs_rhs(tmp_v, beta, k_v, (i_i * 4));
        }
        let error = 0.0;
        for (let j_i = 0; j_i < 4; ++j_i) {
            let term = 0.0;
            for (let k_i = 0; k_i < 7; ++k_i) {
                term += (err_v[k_i] * k_v[((k_i * 4) + j_i)]);
            }
            let q = ((h * term) / (2e-16 + (4e-14 * Math.max(Math.abs(y_v[j_i]), Math.abs(tmp_v[j_i])))));
            error += (q * q);
        }
        error = Math.sqrt((error * 0.25));
        let fac = 10.0;
        if (error > 0.0) {
            fac = (0.9 * Math.pow(error, (-0.2)));
        }
        if (error < 1.0) {
            t = tn;
            fac = Math.min(10.0, fac);
            if (rejected_i != 0) {
                fac = Math.min(1.0, fac);
            }
            rejected_i = 0;
            for (let j_i = 0; j_i < 4; ++j_i) {
                y_v[j_i] = tmp_v[j_i];
                k_v[j_i] = k_v[(24 + j_i)];
            }
        } else {
            rejected_i = 1;
            fac = Math.max(0.2, fac);
        }
        h *= fac;
    }
    return ((((y_v[0] + (y_v[1] * 0.5)) + (y_v[2] * 0.25)) + (y_v[3] * 0.125)) / sumv(y_v, 4));
}

function ngm(id_i) {
    const a_v = scratch(6, 256);
    const v_v = scratch(7, 16);
    const w_v = scratch(8, 16);
    const attack_v = scratch(9, 16);
    let amax = 0.0;
    for (let i_i = 0; i_i < 16; ++i_i) {
        for (let j_i = 0; j_i < 16; ++j_i) {
            let entry = (((14 + ((((19 * i_i) + (13 * j_i)) + id_i) % 17))) / 128.0);
            a_v[((16 * i_i) + j_i)] = entry;
            amax = Math.max(amax, entry);
        }
        v_v[i_i] = 0.0625;
    }
    const scale_v = scratch(10, 256);
    for (let j_i = 0; j_i < 256; ++j_i) {
        scale_v[j_i] = (a_v[j_i] / amax);
    }
    let rho = 0.0;
    for (let it_i = 0; it_i < 512; ++it_i) {
        for (let i_i = 0; i_i < 16; ++i_i) {
            w_v[i_i] = force(scale_v, v_v, i_i, 16);
        }
        rho = sumv(w_v, 16);
        let res = 0.0;
        for (let i_i = 0; i_i < 16; ++i_i) {
            res = Math.max(res, Math.abs((w_v[i_i] - (rho * v_v[i_i]))));
        }
        if (res <= (5e-16 * rho)) {
            break;
        }
        let den = (sumv(v_v, 16) + rho);
        for (let i_i = 0; i_i < 16; ++i_i) {
            v_v[i_i] = ((v_v[i_i] + w_v[i_i]) / den);
        }
    }
    for (let i_i = 0; i_i < 16; ++i_i) {
        v_v[i_i] = 0.0;
    }
    for (let it2_i = 0; it2_i < 512; ++it2_i) {
        for (let i_i = 0; i_i < 16; ++i_i) {
            let seed = (((8 + (i_i % 3))) / 1024.0);
            attack_v[i_i] = (seed + ((1.0 - seed) * (-Math.expm1((-v_v[i_i])))));
        }
        let changed_i = 0;
        for (let i_i = 0; i_i < 16; ++i_i) {
            w_v[i_i] = force(a_v, attack_v, i_i, 16);
            let old = (-Math.expm1((-v_v[i_i])));
            let latest = (-Math.expm1((-w_v[i_i])));
            if (Math.abs((old - latest)) > (4e-16 * latest)) {
                changed_i = 1;
            }
            v_v[i_i] = w_v[i_i];
        }
        if (changed_i == 0) {
            break;
        }
    }
    let size = 0.0;
    for (let i_i = 0; i_i < 16; ++i_i) {
        size += ((1.0 - (((8 + (i_i % 3))) / 1024.0)) * Math.exp((-v_v[i_i])));
    }
    return (((rho * amax) + size) + seirs((0.45 + (((id_i % 31)) / 128.0)), (((8 + (id_i % 7))) / 1024.0)));
}

function birthsum(w_v, x) {
    let s = 0.0;
    let c = 0.0;
    for (let j_i = 0; j_i < 32; ++j_i) {
        let v = (Math.exp((w_v[j_i] - (((j_i + 1)) * x))) - c);
        let z = (s + v);
        c = ((z - s) - v);
        s = z;
    }
    return s;
}

function leslie(id_i) {
    const f_v = scratch(11, 32);
    const surv_v = scratch(12, 31);
    const birth_v = scratch(13, 32);
    const left_v = scratch(14, 32);
    const wl_v = scratch(15, 32);
    const stable_v = scratch(16, 32);
    const right_v = scratch(17, 32);
    const sens_v = scratch(18, 1024);
    const elast_v = scratch(19, 1024);
    const rows_v = scratch(20, 3232);
    let loglife = 0.0;
    let life = 1.0;
    let net = 0.0;
    let correction = 0.0;
    let lo = (-1e+300);
    for (let j_i = 0; j_i < 32; ++j_i) {
        f_v[j_i] = (((1 + (((j_i * 7) + (id_i % 31)) % 13))) / 64.0);
        right_v[j_i] = loglife;
        birth_v[j_i] = (Math.log(f_v[j_i]) + loglife);
        lo = Math.max(lo, (birth_v[j_i] / ((j_i + 1))));
        let a = ((life * f_v[j_i]) - correction);
        let sn = (net + a);
        correction = ((sn - net) - a);
        net = sn;
        if (j_i < 31) {
            surv_v[j_i] = (((102 + ((j_i + id_i) % 15))) / 128.0);
            loglife += Math.log(surv_v[j_i]);
            life *= surv_v[j_i];
        }
        rows_v[j_i] = (((1 + ((id_i + j_i) % 31))) / 16.0);
    }
    let hi = (lo + Math.log(32.0));
    let x = 0.0;
    for (let k_i = 0; k_i < 110; ++k_i) {
        x = (lo + (0.5 * (hi - lo)));
        let y = birthsum(birth_v, x);
        if ((x == lo) || (x == hi) || (y == 1.0)) {
            break;
        }
        if (y > 1.0) {
            lo = x;
        } else {
            hi = x;
        }
    }
    let lam = Math.exp(x);
    let ws = (-1e+300);
    let ls = (-1e+300);
    let last = (-1e+300);
    let mass = 0.0;
    let den = 0.0;
    for (let j_i = 0; j_i < 32; ++j_i) {
        let i_i = (31 - j_i);
        let y = Math.log(f_v[i_i]);
        if (i_i < 31) {
            let z = (Math.log(surv_v[i_i]) + last);
            let mx = Math.max(y, z);
            y = (mx + Math.log((1.0 + Math.exp((Math.min(y, z) - mx)))));
        }
        last = (y - x);
        left_v[i_i] = last;
        ls = Math.max(ls, last);
        right_v[j_i] -= ((j_i) * x);
        ws = Math.max(ws, right_v[j_i]);
        let w = Math.exp((birth_v[j_i] - (((j_i + 1)) * x)));
        mass += w;
        den += (((j_i + 1)) * w);
    }
    const scaled_v = scratch(21, 32);
    let age = 0.0;
    for (let j_i = 0; j_i < 32; ++j_i) {
        scaled_v[j_i] = Math.exp((right_v[j_i] - ws));
        age += scaled_v[j_i];
        wl_v[j_i] = Math.exp((left_v[j_i] - ls));
    }
    let h = 0.0;
    let a = (ws + Math.log(age));
    let pairing = 0.0;
    correction = 0.0;
    for (let j_i = 0; j_i < 32; ++j_i) {
        let term = ((wl_v[j_i] * scaled_v[j_i]) - correction);
        let nxt = (pairing + term);
        correction = ((nxt - pairing) - term);
        pairing = nxt;
    }
    for (let j_i = 0; j_i < 32; ++j_i) {
        stable_v[j_i] = Math.exp((right_v[j_i] - a));
        let i_i = (31 - j_i);
        let f = (Math.exp((birth_v[i_i] - (((i_i + 1)) * x))) / den);
        elast_v[i_i] = f;
        if (i_i < 31) {
            elast_v[(((i_i + 1) * 32) + i_i)] = h;
        }
        h += f;
        let factor = (wl_v[j_i] / pairing);
        for (let z_i = 0; z_i < 32; ++z_i) {
            sens_v[((j_i * 32) + z_i)] = (factor * scaled_v[z_i]);
        }
    }
    for (let i_i = 0; i_i < 100; ++i_i) {
        let s = 0.0;
        let c = 0.0;
        for (let j_i = 0; j_i < 32; ++j_i) {
            let v = ((f_v[j_i] * rows_v[((i_i * 32) + j_i)]) - c);
            let z = (s + v);
            c = ((z - s) - v);
            s = z;
            if (j_i < 31) {
                rows_v[((((i_i + 1) * 32) + j_i) + 1)] = (rows_v[((i_i * 32) + j_i)] * surv_v[j_i]);
            }
        }
        rows_v[((i_i + 1) * 32)] = s;
    }
    return (((((((lam + net) + (den / mass)) + sumv(stable_v, 32)) + (sumv(wl_v, 32) / 32.0)) + (sumv(sens_v, 1024) / 1024.0)) + sumv(elast_v, 1024)) + (sumv(rows_v, 3232) / 3232.0));
}

function gamma_tail(a, x, high_i) {
    let shift = (x - a);
    let delta = (shift / a);
    let dev = ((a * Math.log1p(delta)) - shift);
    let u = (1.0 / a);
    let v = (u * u);
    let rem = (u * ((1.0 / 12.0) + (v * (((-1.0) / 360.0) + (v * ((1.0 / 1260.0) + (v * (((-1.0) / 1680.0) + (v * ((1.0 / 1188.0) + (v * (((-691.0) / 360360.0) + (v * ((1.0 / 156.0) - ((v * 3617.0) / 122400.0)))))))))))))));
    if (x < (a + 1.0)) {
        let s = 1.0;
        let term = 1.0;
        for (let k_i = 1; k_i < 20000; ++k_i) {
            term *= (x / (a + (k_i)));
            s += term;
            if (term <= (s * 2.2e-16)) {
                break;
            }
        }
        let p = Math.min(1.0, Math.exp((((dev - (0.5 * Math.log(a))) - (0.9189385332046728 + rem)) + Math.log(s))));
        if (high_i != 0) {
            return (1.0 - p);
        }
        return p;
    }
    let b = (shift + 1.0);
    let c = 1e+300;
    let d = (1.0 / b);
    let h = d;
    for (let k_i = 1; k_i < 20000; ++k_i) {
        let k = (k_i);
        let an = (k * (a - k));
        b += 2.0;
        d = (1.0 / (b + (an * d)));
        c = (b + (an / c));
        let f = (c * d);
        h *= f;
        if (Math.abs((f - 1.0)) < 8e-16) {
            break;
        }
    }
    let q = Math.min(1.0, Math.exp((((dev + (0.5 * Math.log(a))) - (0.9189385332046728 + rem)) + Math.log(h))));
    if (high_i != 0) {
        return q;
    }
    return (1.0 - q);
}

function qgamma(a, p, high_i) {
    let lo = 0.0;
    let hi = a;
    while ((gamma_tail(a, hi, high_i) < p) == (high_i == 0)) {
        lo = hi;
        hi *= 2.0;
    }
    let x = 0.0;
    for (let j_i = 0; j_i < 1100; ++j_i) {
        x = (lo + (0.5 * (hi - lo)));
        let fx = gamma_tail(a, x, high_i);
        if ((x == lo) || (x == hi) || (fx == p)) {
            break;
        }
        if ((fx < p) == (high_i == 0)) {
            lo = x;
        } else {
            hi = x;
        }
    }
    return x;
}

function renew(id_i) {
    const inc_v = scratch(22, 365);
    const lam_v = scratch(23, 365);
    const weights_v = scratch(24, 4);
    weights_v[0] = 0.125;
    weights_v[1] = 0.25;
    weights_v[2] = 0.5;
    weights_v[3] = 0.125;
    for (let j_i = 0; j_i < 365; ++j_i) {
        inc_v[j_i] = (((1 + (((13 * j_i) + (id_i * 7)) % 37))) / 16.0);
        let s = 0.0;
        let c = 0.0;
        for (let k_i = 0; k_i < Math.min(j_i, 4); ++k_i) {
            let y = ((inc_v[(j_i - (k_i + 1))] * weights_v[k_i]) - c);
            let z = (s + y);
            c = ((z - s) - y);
            s = z;
        }
        lam_v[j_i] = s;
    }
    let total = 0.0;
    for (let j_i = 1; j_i < 16; ++j_i) {
        let a = 2.0;
        let b = 1.0;
        let ac = 0.0;
        let bc = 0.0;
        for (let k_i = j_i; k_i < (j_i + 350); ++k_i) {
            let u = (inc_v[k_i] - ac);
            let v = (lam_v[k_i] - bc);
            let sa = (a + u);
            let sb = (b + v);
            ac = ((sa - a) - u);
            bc = ((sb - b) - v);
            a = sa;
            b = sb;
        }
        total += ((((((a + b) + (a / b)) + (Math.sqrt(a) / b)) + (qgamma(a, 0.025, 0) / b)) + (qgamma(a, 0.5, 0) / b)) + (qgamma(a, (1.0 - 0.975), 1) / b));
    }
    return (total / 10000.0);
}

function extinct(id_i) {
    let mean = (1.5 + (((id_i % 71)) / 16.0));
    let k = (0.25 + (((id_i % 33)) / 8.0));
    if (k == 1.0) {
        return (1.0 / mean);
    }
    let lo = 0.0;
    let hi = 1.0;
    let u = 0.5;
    let dep = 0.0;
    for (let j_i = 0; j_i < 1150; ++j_i) {
        u = (lo + (0.5 * (hi - lo)));
        dep = (k * Math.log1p(((mean * u) / k)));
        if ((u == lo) || (u == hi)) {
            break;
        }
        if (dep > (-Math.log1p((-u)))) {
            lo = u;
        } else {
            hi = u;
        }
    }
    return Math.exp((-dep));
}

const { performance } = require("node:perf_hooks");
let warm = 0, a = 0, b = 0, c = 0;
for (let i = 0; i < 500; ++i) warm += ngm(i) + leslie(i) + renew(i) + extinct(i);
if (!(warm > 0)) throw new Error("invalid warmup");
let t = performance.now();
for (let i = 0; i < 500; ++i) a += ngm(i);
const ta = performance.now() - t;
t = performance.now();
for (let i = 0; i < 5000; ++i) b += leslie(i);
const tb = performance.now() - t;
t = performance.now();
for (let i = 0; i < 1000; ++i) c += renew(i);
for (let i = 0; i < 20000; ++i) c += extinct(i);
const tc = performance.now() - t;
console.log(...[ta, tb, tc].map(x => Math.round(x * 1e6)),
            ...[a, b, c].map(x => Math.floor(x * 1e6 + 0.5)));
