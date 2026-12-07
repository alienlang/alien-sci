// Binary64 reference kernels for the matched electrochemistry benchmark.
'use strict';

function quant(h, i, x) {
    return ((h + ((1 + (i % 1021)) * Math.trunc(Math.floor(((x * 100000.0) + 0.5))))) >>> 0);
}

function checksum(h, data, n) {
    for (let i = 0; i < n; ++i) {
        h = quant(h, i, data[i]);
    }
    return h;
}

function objective(x, freq, obs, n, residual, jac) {
    // Five-coordinate analytic Randles Jacobian and modulus-weighted residuals.
    let rs = Math.exp(x[0]);
    let rct = Math.exp(x[1]);
    let q = Math.exp(x[2]);
    let alpha = x[3];
    let aw = Math.exp(x[4]);
    let ca = Math.cos((1.5707963267948966 * alpha));
    let sa = Math.sin((1.5707963267948966 * alpha));
    let cost = 0.0;
    for (let i = 0; i < n; ++i) {
        let w = (6.283185307179586 * freq[i]);
        let lw = Math.log(w);
        let yp = (q * Math.exp((alpha * lw)));
        let yr = (yp * ca);
        let yi = (yp * sa);
        let wr = ((0.7071067811865476 * aw) / Math.sqrt(w));
        let wi = -(wr);
        let fr = (rct + wr);
        let fi = wi;
        let dr = (1.0 + ((yr * fr) - (yi * fi)));
        let di = ((yr * fi) + (yi * fr));
        let k = Math.max(Math.abs(dr), Math.abs(di));
        let u = (dr / k);
        let v = (di / k);
        let ds = ((u * u) + (v * v));
        let ir = ((u / k) / ds);
        let ii = (-((v / k)) / ds);
        let zr = ((fr * ir) - (fi * ii));
        let zi = ((fr * ii) + (fi * ir));
        let ur = ((ir * ir) - (ii * ii));
        let ui = ((ir * ii) + (ii * ir));
        let qr = ((zr * zr) - (zi * zi));
        let qi = ((zr * zi) + (zi * zr));
        let cr = -(((qr * yr) - (qi * yi)));
        let ci = -(((qr * yi) + (qi * yr)));
        let ar = ((cr * lw) - (ci * 1.5707963267948966));
        let ai = ((cr * 1.5707963267948966) + (ci * lw));
        let er = ((ur * wr) - (ui * wi));
        let ei = ((ur * wi) + (ui * wr));
        let j = (2 * i);
        let m = Math.max(1e-100, Math.max(Math.abs(obs[j]), Math.abs(obs[(j + 1)])));
        let orr = (obs[j] / m);
        let oii = (obs[(j + 1)] / m);
        let weight = ((1.0 / m) / Math.max(1.0, Math.sqrt(((orr * orr) + (oii * oii)))));
        let xr = (weight * ((rs + zr) - obs[j]));
        let xi = (weight * (zi - obs[(j + 1)]));
        residual[j] = xr;
        residual[(j + 1)] = xi;
        cost += ((xr * xr) + (xi * xi));
        let off = (10 * i);
        jac[off] = (weight * rs);
        jac[(off + 1)] = (weight * (rct * ur));
        jac[(off + 2)] = (weight * cr);
        jac[(off + 3)] = (weight * ar);
        jac[(off + 4)] = (weight * er);
        jac[(off + 5)] = 0.0;
        jac[(off + 6)] = (weight * (rct * ui));
        jac[(off + 7)] = (weight * ci);
        jac[(off + 8)] = (weight * ai);
        jac[(off + 9)] = (weight * ei);
    }
    return cost;
}

function gram(jac, residual, rows, a, g) {
    // Compute J'J and J'r using the same row order as the production solver.
    for (let i = 0; i < 5; ++i) {
        let gs = 0.0;
        for (let k = 0; k < rows; ++k) {
            gs += (jac[((5 * k) + i)] * residual[k]);
        }
        g[i] = gs;
        for (let j = i; j < 5; ++j) {
            let s = 0.0;
            for (let k = 0; k < rows; ++k) {
                s += (jac[((5 * k) + i)] * jac[((5 * k) + j)]);
            }
            a[((5 * i) + j)] = s;
            a[((5 * j) + i)] = s;
        }
    }
}

function damped_step(a, g, mu, out) {
    // Solves the damped five-dimensional normal equations by Cholesky.
    let l = new Float64Array(25);
    for (let i = 0; i < 5; ++i) {
        for (let j = 0; j < (i + 1); ++j) {
            let s = 0.0;
            for (let k = 0; k < j; ++k) {
                s += (l[((5 * i) + k)] * l[((5 * j) + k)]);
            }
            let d = a[((5 * i) + j)];
            if ((i == j)) {
                d += (mu * ((d > 0.0) ? d : 1.0));
                if ((d <= s)) {
                    return false;
                }
                l[((5 * i) + j)] = Math.sqrt((d - s));
            } else {
                l[((5 * i) + j)] = ((d - s) / l[((5 * j) + j)]);
            }
        }
    }
    for (let i = 0; i < 5; ++i) {
        let s = 0.0;
        for (let j = 0; j < i; ++j) {
            s += (l[((5 * i) + j)] * out[j]);
        }
        out[i] = ((-(g[i]) - s) / l[((5 * i) + i)]);
    }
    for (let v = 0; v < 5; ++v) {
        let i = (4 - v);
        let s = 0.0;
        for (let j = (i + 1); j < 5; ++j) {
            s += (l[((5 * j) + i)] * out[j]);
        }
        out[i] = ((out[i] - s) / l[((5 * i) + i)]);
    }
    return true;
}

function cnls(freq, data, n, p) {
    // LM with log-positive parameters, direct alpha, and a decrease-only damping schedule.
    p[0] = Math.log(1.2);
    p[1] = Math.log(3.0);
    p[2] = Math.log(0.05);
    p[3] = 0.71;
    p[4] = Math.log(0.8);
    let residual = new Float64Array((2 * n));
    let jac = new Float64Array((10 * n));
    let trial_residual = new Float64Array((2 * n));
    let trial_jac = new Float64Array((10 * n));
    let a = new Float64Array(25);
    let g = new Float64Array(5);
    let d = new Float64Array(5);
    let y = new Float64Array(5);
    let cost = objective(p, freq, data, n, residual, jac);
    let mu = 0.001;
    let refresh = true;
    for (let attempt = 0; attempt < 80; ++attempt) {
        if ((cost < 1e-30)) {
            break;
        }
        if (refresh) {
            gram(jac, residual, (2 * n), a, g);
            refresh = false;
        }
        if (!(damped_step(a, g, mu, d))) {
            mu *= 10.0;
            continue;
        }
        let step = 0.0;
        let valid = true;
        for (let j = 0; j < 5; ++j) {
            step = Math.max(step, Math.abs(d[j]));
            y[j] = (p[j] + d[j]);
            if ((j == 3)) {
                valid = (valid && (y[j] > 0.0) && (y[j] < 1.0));
            } else {
                valid = (valid && (Math.abs(y[j]) < 75.0));
            }
        }
        if (!(valid)) {
            mu *= 10.0;
            continue;
        }
        let new_cost = objective(y, freq, data, n, trial_residual, trial_jac);
        if ((new_cost < cost)) {
            for (let j = 0; j < 5; ++j) {
                p[j] = y[j];
            }
            if (((new_cost < 1e-30) || (step < 2e-14) || ((step < 1e-09) && ((cost - new_cost) <= (2e-14 * cost))))) {
                break;
            }
            for (let j = 0; j < (2 * n); ++j) {
                residual[j] = trial_residual[j];
            }
            for (let j = 0; j < (10 * n); ++j) {
                jac[j] = trial_jac[j];
            }
            cost = new_cost;
            mu = Math.max(1e-15, (0.2 * mu));
            refresh = true;
        } else {
            if (((mu < 0.1) && (step < 2e-12))) {
                break;
            }
            mu *= 10.0;
        }
    }
    for (let i = 0; i < 5; ++i) {
        if ((i != 3)) {
            p[i] = Math.exp(p[i]);
        }
    }
}

function eis_fixture(freq, data, n, count) {
    // Shared geometric frequency window and independent synthetic Randles spectra.
    for (let i = 0; i < n; ++i) {
        freq[i] = Math.exp((-(5.0) + (13.0 * (i / (n - 1)))));
    }
    for (let rep = 0; rep < count; ++rep) {
        let rs = (0.8 + (0.002 * rep));
        let rct = (4.1 + (0.01 * rep));
        let q = (0.032 + (3e-05 * rep));
        let alpha = (0.84 - (0.0002 * rep));
        let aw = (0.6 + (0.003 * rep));
        for (let i = 0; i < n; ++i) {
            let w = (6.283185307179586 * freq[i]);
            let w0 = ((0.7071067811865476 * aw) / Math.sqrt(w));
            let angle = (1.5707963267948966 * alpha);
            let yp = (q * Math.exp((alpha * Math.log(w))));
            let yr = (yp * Math.cos(angle));
            let yi = (yp * Math.sin(angle));
            let fr = (rct + w0);
            let fi = -(w0);
            let dr = (1.0 + ((yr * fr) - (yi * fi)));
            let di = ((yr * fi) + (yi * fr));
            let ds = ((dr * dr) + (di * di));
            let j = (2 * ((rep * n) + i));
            data[j] = (rs + (((fr * dr) + (fi * di)) / ds));
            data[(j + 1)] = (((fi * dr) - (fr * di)) / ds);
        }
    }
}

function eis(count, n, freq, data) {
    let h = 0;
    let p = new Float64Array(5);
    let obs = new Float64Array((2 * n));
    for (let rep = 0; rep < count; ++rep) {
        for (let i = 0; i < (2 * n); ++i) {
            obs[i] = data[(((rep * 2) * n) + i)];
        }
        cnls(freq, obs, n, p);
        h = checksum(h, p, 5);
    }
    return h;
}

function volume(i) {
    let x = i;
    return (1.0 + (3.0 * (x * (x + 1.0))));
}

function factor(a, impulse, n, dt, sign) {
    // Conservative volume weights and a precomputed Thomas factor/flux response.
    let rate = (1e-13 / (1e-05 * 1e-05));
    let x = n;
    let k = (1.5 * ((x * x) * (rate * dt)));
    let upper = 0.0;
    for (let i = 0; i < n; ++i) {
        let f = i;
        let norm = (k / volume(i));
        let l = (norm * (f * f));
        let r = (((i + 1) < n) ? (norm * ((f + 1.0) * (f + 1.0))) : 0.0);
        let d = (1.0 / (1.0 + ((l * (1.0 - upper)) + r)));
        upper = (r * d);
        a[(4 * i)] = l;
        a[((4 * i) + 1)] = r;
        a[((4 * i) + 2)] = d;
        a[((4 * i) + 3)] = upper;
    }
    let rhs = (((sign / 18000.0) * dt) * ((x * (x * x)) / volume((n - 1))));
    impulse[(n - 1)] = (rhs * a[((4 * (n - 1)) + 2)]);
    for (let t = 0; t < (n - 1); ++t) {
        let i = ((n - 2) - t);
        impulse[i] = (impulse[(i + 1)] * a[((4 * i) + 3)]);
    }
}

function solve_shells(a, impulse, x, d, n, current) {
    // Advances the zero-flux system, adds the affine flux response, and returns volume average.
    let prev = 0.0;
    for (let i = 0; i < n; ++i) {
        let y = x[i];
        let l = ((i > 0) ? x[(i - 1)] : y);
        let r = (((i + 1) < n) ? x[(i + 1)] : y);
        let b = (y + ((a[(4 * i)] * (l - y)) + (a[((4 * i) + 1)] * (r - y))));
        prev = (a[((4 * i) + 2)] * (b + (a[(4 * i)] * prev)));
        d[i] = prev;
    }
    prev = 0.0;
    for (let j = 0; j < n; ++j) {
        let i = ((n - 1) - j);
        prev = (d[i] + (prev * a[((4 * i) + 3)]));
        d[i] = prev;
    }
    let s = 0.0;
    for (let i = 0; i < n; ++i) {
        let y = (d[i] + (current * impulse[i]));
        x[i] = y;
        s += (y * volume(i));
    }
    let f = n;
    return (s / (f * (f * f)));
}

function moment(h, x, y, z, d, e) {
    return ((x + (h * ((-(2.0) * y) + (h * z)))) / (1.0 + (h * ((-(2.0) * d) + (h * e)))));
}

function spm(cells, n, steps) {
    let h = 0;
    let hs = (1.0 / n);
    let m1 = moment(hs, 0.5, 0.3333333333333333, 0.25, 0.5, 0.3333333333333333);
    let m2 = moment(hs, 1.5, 2.3333333333333335, 3.75, 1.5, 2.3333333333333335);
    let n1 = moment(hs, 0.3333333333333333, 0.25, 0.2, 0.5, 0.3333333333333333);
    let n2 = moment(hs, 2.3333333333333335, 3.75, 6.2, 1.5, 2.3333333333333335);
    let sb = (n1 / (n2 - n1));
    let sa = (hs * (m1 - (sb * (m2 - m1))));
    let grad = ((1.0 / 18000.0) / (3.0 * (1e-13 / (1e-05 * 1e-05))));
    let dt = 3.6;
    for (let rep = 0; rep < cells; ++rep) {
        let i = (1.0 + (0.02 * rep));
        let ap = new Float64Array((4 * n));
        let an = new Float64Array((4 * n));
        let bp = new Float64Array(n);
        let bn = new Float64Array(n);
        let p = new Float64Array(n);
        let q = new Float64Array(n);
        let dp = new Float64Array(n);
        let dn = new Float64Array(n);
        let trace = new Float64Array((9 * steps));
        factor(ap, bp, n, dt, 1.0);
        factor(an, bn, n, dt, -(1.0));
        for (let j = 0; j < n; ++j) {
            p[j] = 0.2;
            q[j] = 0.8;
        }
        let temp = 298.15;
        for (let j = 0; j < steps; ++j) {
            let mp = solve_shells(ap, bp, p, dp, n, i);
            let mn = solve_shells(an, bn, q, dn, n, i);
            let sp = (p[(n - 1)] + ((sb * (p[(n - 1)] - p[(n - 2)])) + (sa * (i * grad))));
            let sn = (q[(n - 1)] + ((sb * (q[(n - 1)] - q[(n - 2)])) + (sa * (i * -(grad)))));
            let yn = (1.0 - sn);
            let up = (4.35 - (sp * (0.6 + (sp * 0.35))));
            let un = (0.06 + (yn * (0.1 + (0.2 * yn))));
            let ocv = (up - un);
            let ip = (8.0 * (2.0 * Math.sqrt((sp * (1.0 - sp)))));
            let inn = (8.0 * (2.0 * Math.sqrt((sn * (1.0 - sn)))));
            let vt = (8.617333262145179e-05 * temp);
            let vp = (vt * (2.0 * Math.asinh((0.5 * (i / ip)))));
            let vn = (vt * (2.0 * Math.asinh((0.5 * (i / inn)))));
            let volt = (ocv - ((vp + vn) + (i * 0.025)));
            let k = (dt * (1.0 / 170.0));
            let b = (0.5 * (k * 0.25));
            temp += (((k * (i * (ocv - volt))) - ((2.0 * b) * (temp - 298.15))) / (1.0 + b));
            let off = (9 * j);
            trace[off] = ((j + 1) * dt);
            trace[(off + 1)] = i;
            trace[(off + 2)] = volt;
            trace[(off + 3)] = ocv;
            trace[(off + 4)] = temp;
            trace[(off + 5)] = sp;
            trace[(off + 6)] = sn;
            trace[(off + 7)] = mp;
            trace[(off + 8)] = mn;
        }
        h = checksum(h, trace, (9 * steps));
    }
    return h;
}

function mesh(i, n, end) {
    let x = (i / n);
    return (end * (x * (0.075 + (0.925 * x))));
}

function cv(count, n, half) {
    let h = 0;
    let span = 48.0;
    let vt = (8.617333262145179e-05 * 298.15);
    let dt = ((2.0 * span) / half);
    let end = (18.0 * Math.sqrt(span));
    let hh = mesh(1, n, end);
    let xx = mesh(2, n, end);
    let d0 = (xx / (hh * (xx - hh)));
    let d1 = (hh / (xx * (xx - hh)));
    let far = (1.0 / (1.0 + Math.exp(span)));
    for (let rep = 0; rep < count; ++rep) {
        let scan = (0.025 + (0.01 * rep));
        let amp = (96485.33212331001 * (0.0001 * (10.0 * (Math.sqrt(1e-09) * Math.sqrt((scan / vt))))));
        let a = new Float64Array((4 * n));
        let old = new Float64Array((n + 1));
        let w = new Float64Array((n + 1));
        let trace = new Float64Array(((4 * half) + 2));
        let prev = 0.0;
        for (let i = 1; i < n; ++i) {
            let x = mesh(i, n, end);
            let h0 = (x - mesh((i - 1), n, end));
            let h1 = (mesh((i + 1), n, end) - x);
            let l = (dt / (h0 * (h0 + h1)));
            let r = (dt / (h1 * (h0 + h1)));
            let d = (1.0 / (1.0 + ((l * (1.0 - prev)) + r)));
            prev = (r * d);
            a[(4 * i)] = l;
            a[((4 * i) + 1)] = r;
            a[((4 * i) + 2)] = d;
            a[((4 * i) + 3)] = prev;
        }
        for (let j = 0; j < (n + 1); ++j) {
            old[j] = far;
        }
        trace[0] = (-(span) * vt);
        for (let j = 1; j < ((2 * half) + 1); ++j) {
            let p = ((j <= half) ? j : ((2 * half) - j));
            let e = (span * (((2 * p) / half) - 1.0));
            let s = (1.0 / (1.0 + Math.exp(-(e))));
            prev = s;
            for (let i = 1; i < n; ++i) {
                let x = old[i];
                let b = (x + ((a[(4 * i)] * (old[(i - 1)] - x)) + (a[((4 * i) + 1)] * (old[(i + 1)] - x))));
                prev = (a[((4 * i) + 2)] * (b + (a[(4 * i)] * prev)));
                w[i] = prev;
            }
            w[(n - 1)] += (far * a[((4 * (n - 1)) + 3)]);
            prev = 0.0;
            for (let t = 0; t < (n - 1); ++t) {
                let i = ((n - 1) - t);
                prev = (w[i] + (prev * a[((4 * i) + 3)]));
                old[i] = prev;
            }
            old[0] = s;
            trace[(2 * j)] = (e * vt);
            trace[((2 * j) + 1)] = ((((s - old[1]) * d0) - ((s - old[2]) * d1)) * amp);
        }
        h = checksum(h, trace, ((4 * half) + 2));
    }
    return h;
}

const freq = new Float64Array(60);
const data = new Float64Array(100 * 120);
eis_fixture(freq, data, 60, 100);
// Warm the same kernels for 500 small calls each and then one full batch.
let warm = 0;
for (let j = 0; j < 500; ++j) {
    warm ^= eis(1,60,freq,data) ^ spm(1,40,12) ^ cv(1,128,8);
}
if (warm !== 0) throw new Error('unstable short warmup');
const wa = eis(100,60,freq,data), wb = spm(20,40,1000), wc = cv(10,128,400);
const tick = () => performance.now();
const start = tick();
const a = eis(100,60,freq,data);
const middle = tick();
const b = spm(20,40,1000);
const last = tick();
const c = cv(10,128,400);
const end = tick();
if (wa !== a || wb !== b || wc !== c) throw new Error('unstable checksum');
console.log(Math.round((middle-start)*1e6), Math.round((last-middle)*1e6), Math.round((end-last)*1e6), a,b,c);
