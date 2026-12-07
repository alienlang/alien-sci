// Packed binary64 baseline. SplitMix64 uses two unsigned 32-bit limbs.
'use strict';
function require(ok) { if (!ok) throw new Error('loss of positive definiteness or invalid mode'); }
function advance_rng(state) {
    const lo = (state[0] + 0x7f4a7c15) >>> 0;
    state[1] = (state[1] + 0x9e3779b9 + (lo < state[0] ? 1 : 0)) >>> 0;
    state[0] = lo;
}
// Upper word of a 32x32 product, assembled from exact 16-bit partial products.
function mul_high(a, b) {
    const al = a & 0xffff, ah = a >>> 16, bl = b & 0xffff, bh = b >>> 16;
    const carry = (Math.imul(al, bl) >>> 16) + (Math.imul(ah, bl) >>> 0) + (Math.imul(al, bh) >>> 0);
    return (Math.imul(ah, bh) + Math.trunc(carry / 65536)) | 0;
}
function uniform(state) {
    let lo = state[0], hi = state[1];
    let a = lo ^ ((lo >>> 30) | (hi << 2)), b = hi ^ (hi >>> 30);
    lo = Math.imul(a, 0x1ce4e5b9);
    hi = (mul_high(a, 0x1ce4e5b9) + Math.imul(a, 0xbf58476d) + Math.imul(b, 0x1ce4e5b9)) | 0;
    a = lo ^ ((lo >>> 27) | (hi << 5)); b = hi ^ (hi >>> 27);
    lo = Math.imul(a, 0x133111eb);
    hi = (mul_high(a, 0x133111eb) + Math.imul(a, 0x94d049bb) + Math.imul(b, 0x133111eb)) | 0;
    const low = lo ^ ((lo >>> 31) | (hi << 1)), high = hi ^ (hi >>> 31);
    return ((high >>> 0) * 2097152 + (low >>> 11)) / 9007199254740992.0;
}

function copy_span(a, i, b, j, n) {
    for (let k = 0; k < n; k++) {
        b[(j + k)] = a[(i + k)];
    }
}

function mm(a, b, out, m, n, p, transpose) {
    for (let i = 0; i < m; i++) {
        for (let j = 0; j < p; j++) {
            let s = 0.0;
            for (let k = 0; k < n; k++) {
                let index = ((k * p) + j);
                if (transpose == 1) {
                    index = ((j * n) + k);
                }
                s += (a[((i * n) + k)] * b[index]);
            }
            out[((i * p) + j)] = s;
        }
    }
}

function ident(out, n, variance) {
    for (let i = 0; i < n; i++) {
        out[(i * (n + 1))] = variance;
    }
}

function sym(a, n) {
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < i; j++) {
            let v = ((0.5 * a[((i * n) + j)]) + (0.5 * a[((j * n) + i)]));
            a[((i * n) + j)] = v;
            a[((j * n) + i)] = v;
        }
    }
}

function chol(a, l, n) {
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < (i + 1); j++) {
            let v = a[((i * n) + j)];
            for (let k = 0; k < j; k++) {
                v -= (l[((i * n) + k)] * l[((j * n) + k)]);
            }
            if (i == j) {
                require(v > 0.0);
                l[((i * n) + j)] = Math.sqrt(v);
            } else {
                l[((i * n) + j)] = (v / l[((j * n) + j)]);
            }
        }
    }
}

function solve(b, l, x, rows, n) {
    for (let i = 0; i < rows; i++) {
        for (let j = 0; j < n; j++) {
            let v = b[((i * n) + j)];
            for (let k = 0; k < j; k++) {
                v -= (l[((j * n) + k)] * x[((i * n) + k)]);
            }
            x[((i * n) + j)] = (v / l[((j * n) + j)]);
        }
        for (let z = 0; z < n; z++) {
            let j = ((n - 1) - z);
            let v = x[((i * n) + j)];
            for (let k = (j + 1); k < n; k++) {
                v -= (l[((k * n) + j)] * x[((i * n) + k)]);
            }
            x[((i * n) + j)] = (v / l[((j * n) + j)]);
        }
    }
}

function likelihood(d, l, n) {
    const u = new Float64Array(n);
    let ds = 0.0;
    let s = 0.0;
    for (let i = 0; i < n; i++) {
        let v = d[i];
        for (let j = 0; j < i; j++) {
            v -= (l[((i * n) + j)] * u[j]);
        }
        u[i] = (v / l[((i * n) + i)]);
        ds += (u[i] * u[i]);
        s += Math.log(l[((i * n) + i)]);
    }
    return ((-0.5) * ((n * 1.8378770664093453) + ((2.0 * s) + ds)));
}

function noise(t, j) {
    return ((((73 * t) + (j * 31)) % 91) - 45.0);
}

function wrap(x) {
    if (x >= 3.141592653589793) {
        return (x - 6.283185307179586);
    }
    if (x < (-3.141592653589793)) {
        return (x + 6.283185307179586);
    }
    return x;
}

function radar_f(x, y) {
    y[0] = (((0.997 * x[0]) + (0.1 * x[3])) + 0.12);
    y[1] = (((0.997 * x[1]) + (0.1 * x[4])) + 0.04);
    y[2] = (((0.997 * x[2]) + (0.1 * x[5])) + 0.025);
    for (let i = 3; i < 6; i++) {
        y[i] = (0.96 * x[i]);
    }
}

function radar_h(x, y) {
    let xy = ((x[0] * x[0]) + (x[1] * x[1]));
    y[0] = Math.sqrt((xy + (x[2] * x[2])));
    y[1] = Math.atan2(x[1], x[0]);
    y[2] = Math.atan2(x[2], Math.sqrt(xy));
}

function radar_fixture(ys) {
    const x = new Float64Array([30.0, 11.0, 7.0, 0.28, (-0.12), 0.06]);
    const tmp = new Float64Array(6);
    const obs = new Float64Array(3);
    for (let t = 0; t < 2000; t++) {
        radar_f(x, tmp);
        copy_span(tmp, 0, x, 0, 6);
        radar_h(x, obs);
        ys[(3 * t)] = (obs[0] + (0.001 * noise(t, 0)));
        ys[((3 * t) + 1)] = (obs[1] + (6e-05 * noise(t, 1)));
        ys[((3 * t) + 2)] = (obs[2] + (6e-05 * noise(t, 2)));
    }
}

function rank(l, x, n, sign) {
    for (let j = 0; j < n; j++) {
        let a = x[j];
        if (a != 0.0) {
            let d = l[((j * n) + j)];
            let q = Math.hypot(d, a);
            if (sign < 0.0) {
                let mag = Math.abs(a);
                require(mag < d);
                q = (Math.sqrt((d - mag)) * (Math.sqrt(d) * Math.sqrt((1.0 + (mag / d)))));
            }
            let c = (d / q);
            let s = (a / q);
            l[((j * n) + j)] = q;
            for (let i = (j + 1); i < n; i++) {
                let e = l[((i * n) + j)];
                l[((i * n) + j)] = ((c * e) + ((sign * s) * x[i]));
                x[i] = ((c * x[i]) - (s * e));
            }
        }
    }
}

function qr(d, rn, l, n, p, w, w0) {
    let rows = (p + (2 * n));
    const a = new Float64Array((rows * p));
    for (let i = 0; i < p; i++) {
        for (let j = 0; j < p; j++) {
            a[((i * p) + j)] = rn[((j * p) + i)];
        }
    }
    let wt = Math.sqrt(w);
    for (let i = 0; i < ((2 * n) * p); i++) {
        a[((p * p) + i)] = (wt * d[(p + i)]);
    }
    const v = new Float64Array(rows);
    for (let j = 0; j < p; j++) {
        let h = 0.0;
        for (let i = j; i < rows; i++) {
            h = Math.hypot(h, a[((i * p) + j)]);
        }
        let s = 1.0;
        let u = a[((j * p) + j)];
        if (u < 0.0) {
            s = (-1.0);
        }
        for (let i = j; i < rows; i++) {
            v[i] = (a[((i * p) + j)] / h);
        }
        v[j] += s;
        let tau = (1.0 / (1.0 + (Math.abs(u) / h)));
        for (let k = (j + 1); k < p; k++) {
            let dot = 0.0;
            for (let i = j; i < rows; i++) {
                dot += (a[((i * p) + k)] * v[i]);
            }
            for (let i = j; i < rows; i++) {
                a[((i * p) + k)] -= ((tau * dot) * v[i]);
            }
        }
        a[((j * p) + j)] = ((-s) * h);
    }
    const cv = new Float64Array(p);
    for (let i = 0; i < p; i++) {
        for (let j = 0; j < (i + 1); j++) {
            let sign = 1.0;
            if (a[((j * p) + j)] < 0.0) {
                sign = (-1.0);
            }
            l[((i * p) + j)] = (sign * a[((j * p) + i)]);
        }
        cv[i] = (Math.sqrt(Math.abs(w0)) * d[i]);
    }
    let sign0 = 1.0;
    if (w0 < 0.0) {
        sign0 = (-1.0);
    }
    rank(l, cv, p, sign0);
}

function udiff(a, b, mode, j) {
    let d = (a - b);
    if (mode == 1 && j > 0) {
        return wrap(d);
    }
    return d;
}

function transform(mode, x, l, rn, mean, root, cross, n, p) {
    let scale = (0.25 * n);
    let gamma = Math.sqrt(scale);
    let w = (0.5 / scale);
    let w0 = (-0.25);
    const a = new Float64Array((((2 * n) + 1) * n));
    const b = new Float64Array((((2 * n) + 1) * p));
    const cur = new Float64Array(n);
    const cy = new Float64Array(p);
    for (let i = 0; i < ((2 * n) + 1); i++) {
        if (i == 0) {
            copy_span(x, 0, cur, 0, n);
        } else {
            let sign = gamma;
            if ((i % 2) == 0) {
                sign = (-gamma);
            }
            for (let j = 0; j < n; j++) {
                cur[j] = (x[j] + (sign * l[((j * n) + Math.trunc((i - 1) / 2))]));
            }
        }
        if (mode == 0) {
            radar_f(cur, cy);
        } else {
            radar_h(cur, cy);
        }
        for (let j = 0; j < n; j++) {
            a[((i * n) + j)] = (cur[j] - x[j]);
        }
        copy_span(cy, 0, b, (i * p), p);
    }
    for (let j = 0; j < p; j++) {
        let z = 0.0;
        for (let k = 0; k < n; k++) {
            let i = (1 + (2 * k));
            z += (udiff(b[((i * p) + j)], b[j], mode, j) + udiff(b[(((i + 1) * p) + j)], b[j], mode, j));
        }
        mean[j] = (b[j] + (w * z));
    }
    for (let i = 0; i < ((2 * n) + 1); i++) {
        for (let j = 0; j < p; j++) {
            b[((i * p) + j)] = udiff(b[((i * p) + j)], mean[j], mode, j);
        }
    }
    qr(b, rn, root, n, p, w, w0);
    for (let i = 0; i < n; i++) {
        for (let j = 0; j < p; j++) {
            let s = 0.0;
            for (let k = 1; k < ((2 * n) + 1); k++) {
                s += (a[((k * n) + i)] * b[((k * p) + j)]);
            }
            cross[((i * p) + j)] = ((w * s) + (w0 * (a[i] * b[j])));
        }
    }
}

function radar_work(ys, out) {
    const x = new Float64Array([30.25, 11.0, 7.0, 0.28, (-0.12), 0.06]);
    const l = new Float64Array(36);
    ident(l, 6, Math.sqrt(0.2));
    const q = new Float64Array(36);
    const r = new Float64Array(9);
    ident(q, 6, 0.02);
    r[0] = 0.125;
    r[4] = 0.005;
    r[8] = 0.005;
    const tx = new Float64Array((2000 * 6));
    const tl = new Float64Array((2000 * 36));
    const tp = new Float64Array((2000 * 6));
    const tr = new Float64Array((2000 * 36));
    const tc = new Float64Array((2000 * 36));
    let ll = 0.0;
    let c = 0.0;
    for (let t = 0; t < 2000; t++) {
        const xp = new Float64Array(6);
        const lp = new Float64Array(36);
        const cp = new Float64Array(36);
        const y = new Float64Array(3);
        const sy = new Float64Array(9);
        const cross = new Float64Array(18);
        const d = new Float64Array(3);
        const gain = new Float64Array(18);
        const u = new Float64Array(18);
        const col = new Float64Array(6);
        const shift = new Float64Array(6);
        transform(0, x, l, q, xp, lp, cp, 6, 6);
        transform(1, xp, lp, r, y, sy, cross, 6, 3);
        for (let j = 0; j < 3; j++) {
            d[j] = udiff(ys[((3 * t) + j)], y[j], 1, j);
        }
        solve(cross, sy, gain, 6, 3);
        mm(gain, d, shift, 6, 3, 1, 0);
        mm(gain, sy, u, 6, 3, 3, 0);
        for (let i = 0; i < 6; i++) {
            x[i] = (xp[i] + shift[i]);
        }
        copy_span(lp, 0, l, 0, 36);
        for (let j = 0; j < 3; j++) {
            for (let i = 0; i < 6; i++) {
                col[i] = u[((i * 3) + j)];
            }
            rank(l, col, 6, (-1.0));
        }
        copy_span(xp, 0, tp, (6 * t), 6);
        copy_span(lp, 0, tr, (36 * t), 36);
        copy_span(cp, 0, tc, (36 * t), 36);
        copy_span(x, 0, tx, (6 * t), 6);
        copy_span(l, 0, tl, (36 * t), 36);
        let llinc = (likelihood(d, sy, 3) - c);
        let s = (ll + llinc);
        c = ((s - ll) - llinc);
        ll = s;
        out[0] += x[0];
        out[1] += (l[0] * l[0]);
    }
    out[2] = ll;
    const smooth = new Float64Array((2000 * 6));
    copy_span(x, 0, smooth, (1999 * 6), 6);
    for (let i = 0; i < 1999; i++) {
        let t = (1998 - i);
        const xp = new Float64Array(6);
        const lp = new Float64Array(36);
        const cp = new Float64Array(36);
        const lf = new Float64Array(36);
        const dx = new Float64Array(6);
        const shift = new Float64Array(6);
        const gain = new Float64Array(36);
        const pp = new Float64Array(36);
        const ps = new Float64Array(36);
        const pf = new Float64Array(36);
        const tmp = new Float64Array(36);
        const nc = new Float64Array(36);
        copy_span(tp, ((t + 1) * 6), xp, 0, 6);
        copy_span(tr, ((t + 1) * 36), lp, 0, 36);
        copy_span(tc, ((t + 1) * 36), cp, 0, 36);
        copy_span(tl, (t * 36), lf, 0, 36);
        for (let j = 0; j < 6; j++) {
            dx[j] = (x[j] - xp[j]);
        }
        solve(cp, lp, gain, 6, 6);
        mm(gain, dx, shift, 6, 6, 1, 0);
        mm(lp, lp, pp, 6, 6, 6, 1);
        mm(l, l, ps, 6, 6, 6, 1);
        mm(lf, lf, pf, 6, 6, 6, 1);
        for (let j = 0; j < 36; j++) {
            ps[j] -= pp[j];
        }
        mm(gain, ps, tmp, 6, 6, 6, 0);
        mm(tmp, gain, nc, 6, 6, 6, 1);
        for (let j = 0; j < 36; j++) {
            nc[j] += pf[j];
        }
        sym(nc, 6);
        chol(nc, l, 6);
        for (let j = 0; j < 6; j++) {
            x[j] = (tx[((t * 6) + j)] + shift[j]);
        }
        copy_span(x, 0, smooth, (t * 6), 6);
    }
    for (let t = 0; t < 2000; t++) {
        out[3] += smooth[((t * 6) + 2)];
    }
}

function pf_f(x, z, dst) {
    dst[0] = ((x[0] + (0.25 * x[2])) + (0.045 * z[0]));
    dst[1] = ((x[1] + (0.25 * x[3])) + (0.045 * z[1]));
    dst[2] = ((0.98 * x[2]) + (0.025 * z[2]));
    dst[3] = ((0.98 * x[3]) + (0.025 * z[3]));
}

function pf_h(x, y) {
    y[0] = Math.atan2(x[1], x[0]);
    y[1] = Math.atan2((x[1] - 3.0), (x[0] - 24.0));
}

function pf_fixture(ys, flat) {
    const x = new Float64Array([12.0, (-4.0), 0.12, 0.18]);
    for (let i = 0; i < 8000; i++) {
        for (let j = 0; j < 4; j++) {
            flat[((4 * i) + j)] = (x[j] + (0.01 * ((((29 * i) + (31 * j)) % 101) - 50.0)));
        }
    }
    const z = new Float64Array(4);
    const next = new Float64Array(4);
    const out = new Float64Array(2);
    for (let t = 0; t < 100; t++) {
        pf_f(x, z, next);
        copy_span(next, 0, x, 0, 4);
        pf_h(x, out);
        for (let j = 0; j < 2; j++) {
            ys[((t * 2) + j)] = (out[j] + (0.0005 * noise(t, j)));
        }
    }
}

function pf_work(ys, flat, out) {
    let n = 8000;
    const bank = new Float64Array((n * 4));
    const nxt = new Float64Array((n * 4));
    const lw = new Float64Array(n);
    const w = new Float64Array(n);
    const obs_log = new Float64Array(n);
    const z = new Float64Array(4);
    const x = new Float64Array(4);
    const y = new Float64Array(2);
    const dst = new Float64Array(4);
    const state = new Uint32Array([7654, 0]);
    let uni = (-Math.log(n));
    copy_span(flat, 0, bank, 0, (n * 4));
    for (let i = 0; i < n; i++) {
        lw[i] = uni;
    }
    for (let t = 0; t < 100; t++) {
        let peak = (-1e+300);
        let anchor = (-1e+300);
        for (let i = 0; i < n; i++) {
            for (let j = 0; j < 4; j++) {
                advance_rng(state);
                let u = (1.0 - uniform(state));
                advance_rng(state);
                let v = (1.0 - uniform(state));
                z[j] = (Math.sqrt(((-2.0) * Math.log(u))) * Math.cos((6.283185307179586 * v)));
            }
            copy_span(bank, (i * 4), x, 0, 4);
            pf_f(x, z, dst);
            copy_span(dst, 0, nxt, (4 * i), 4);
            pf_h(dst, y);
            let e0 = wrap((ys[(2 * t)] - y[0]));
            let e1 = wrap((ys[((2 * t) + 1)] - y[1]));
            let d = (4.153587480698636 - (200.0 * ((e0 * e0) + (e1 * e1))));
            obs_log[i] = d;
            if (d > anchor) {
                anchor = d;
            }
        }
        for (let i = 0; i < n; i++) {
            lw[i] += (obs_log[i] - anchor);
            if (lw[i] > peak) {
                peak = lw[i];
            }
        }
        let total = 0.0;
        let ss = 0.0;
        let c = 0.0;
        let cc = 0.0;
        for (let j = 0; j < n; j++) {
            let i = ((n - 1) - j);
            let d = Math.exp((lw[i] - peak));
            let a = (d - c);
            let aa = ((d * d) - cc);
            let v = (total + a);
            let vv = (ss + aa);
            c = ((v - total) - a);
            cc = ((vv - ss) - aa);
            total = v;
            ss = vv;
        }
        let lm = Math.log(total);
        let ess = ((total * total) / ss);
        const mean = new Float64Array(4);
        const cov = new Float64Array(16);
        let mass = 0.0;
        let cm = 0.0;
        for (let i = 0; i < n; i++) {
            lw[i] = ((lw[i] - peak) - lm);
            let v = Math.exp(lw[i]);
            w[i] = v;
            let a = (v - cm);
            let s = (mass + a);
            cm = ((s - mass) - a);
            mass = s;
            for (let j = 0; j < 4; j++) {
                mean[j] += (v * nxt[((4 * i) + j)]);
            }
        }
        for (let i = 0; i < n; i++) {
            for (let j = 0; j < 4; j++) {
                let u = (w[i] * (nxt[((4 * i) + j)] - mean[j]));
                for (let k = 0; k < (j + 1); k++) {
                    cov[((j * 4) + k)] += (u * (nxt[((4 * i) + k)] - mean[k]));
                    cov[((k * 4) + j)] = cov[((j * 4) + k)];
                }
            }
        }
        out[0] += mean[0];
        out[1] += cov[0];
        out[2] += (anchor + (peak + lm));
        out[3] += (ess / n);
        if (ess < (0.65 * n)) {
            advance_rng(state);
            let u = uniform(state);
            let pick = 0;
            let edge = w[0];
            for (let i = 0; i < n; i++) {
                let pos = (mass * ((i + u) / n));
                while ((pick + 1) < n && pos >= edge) {
                    pick += 1;
                    edge += w[pick];
                }
                copy_span(nxt, (4 * pick), bank, (4 * i), 4);
                lw[i] = uni;
            }
        } else {
            copy_span(nxt, 0, bank, 0, (n * 4));
        }
    }
}

function imm_matrix(kind, f) {
    for (let i = 0; i < 25; i++) {
        f[i] = 0.0;
    }
    let a = 0.25;
    let b = 0.0;
    let s = 0.0;
    let c = 1.0;
    if (kind == 2) {
        s = Math.sin(0.045);
        c = Math.cos(0.045);
        a = (s / 0.18);
        b = ((1.0 - c) / 0.18);
    }
    f[0] = 1.0;
    f[6] = 1.0;
    f[2] = a;
    f[3] = (-b);
    f[7] = b;
    f[8] = a;
    f[12] = c;
    f[13] = (-s);
    f[17] = s;
    f[18] = c;
    f[24] = 0.98;
    if (kind == 1) {
        f[4] = 0.03125;
        f[9] = 0.015625;
        f[14] = 0.25;
        f[19] = 0.125;
        f[24] = 0.998;
    }
}

function imm_fixture(ys, mats) {
    const f = new Float64Array(25);
    for (let i = 0; i < 3; i++) {
        imm_matrix(i, f);
        copy_span(f, 0, mats, (i * 25), 25);
    }
    const x = new Float64Array([12.0, (-4.0), 0.8, 0.35, 0.08]);
    const q = new Float64Array(5);
    for (let t = 0; t < 2000; t++) {
        let j = Math.trunc((t % 180) / 60);
        copy_span(mats, (j * 25), f, 0, 25);
        mm(f, x, q, 5, 5, 1, 0);
        copy_span(q, 0, x, 0, 5);
        for (let i = 0; i < 2; i++) {
            ys[((2 * t) + i)] = (x[i] + (0.002 * noise(t, i)));
        }
    }
}

function ekf(f, x, p, ll, y, post, cov) {
    const xp = new Float64Array(5);
    const w = new Float64Array(25);
    const pp = new Float64Array(25);
    const cm = new Float64Array(10);
    const s = new Float64Array(4);
    const sl = new Float64Array(4);
    const j = new Float64Array(10);
    const d = new Float64Array(2);
    const v = new Float64Array(5);
    const a = new Float64Array(25);
    mm(f, x, xp, 5, 5, 1, 0);
    mm(f, p, w, 5, 5, 5, 0);
    mm(w, f, pp, 5, 5, 5, 1);
    for (let i = 0; i < 5; i++) {
        pp[(i * 6)] += 0.0004;
    }
    sym(pp, 5);
    for (let i = 0; i < 5; i++) {
        for (let k = 0; k < 2; k++) {
            cm[((i * 2) + k)] = pp[((i * 5) + k)];
        }
    }
    s[0] = (pp[0] + 0.04);
    s[1] = pp[1];
    s[2] = pp[5];
    s[3] = (pp[6] + 0.04);
    chol(s, sl, 2);
    d[0] = (y[0] - xp[0]);
    d[1] = (y[1] - xp[1]);
    solve(cm, sl, j, 5, 2);
    mm(j, d, v, 5, 2, 1, 0);
    for (let i = 0; i < 5; i++) {
        post[i] = (xp[i] + v[i]);
        a[(i * 5)] = (-j[(i * 2)]);
        a[((i * 5) + 1)] = (-j[((i * 2) + 1)]);
        a[(i * 6)] += 1.0;
        cm[(i * 2)] = (j[(i * 2)] * 0.04);
        cm[((i * 2) + 1)] = (j[((i * 2) + 1)] * 0.04);
    }
    mm(a, pp, w, 5, 5, 5, 0);
    mm(w, a, cov, 5, 5, 5, 1);
    mm(cm, j, w, 5, 2, 5, 1);
    for (let i = 0; i < 25; i++) {
        cov[i] += w[i];
    }
    sym(cov, 5);
    ll[0] = likelihood(d, sl, 2);
}

function mix(xs, ps, w, x, p) {
    for (let j = 0; j < 5; j++) {
        let s = 0.0;
        for (let i = 0; i < 3; i++) {
            s += (w[i] * xs[((i * 5) + j)]);
        }
        x[j] = s;
    }
    for (let j = 0; j < 5; j++) {
        for (let k = 0; k < (j + 1); k++) {
            let v = 0.0;
            for (let i = 0; i < 3; i++) {
                let dx = (xs[((i * 5) + j)] - x[j]);
                let dy = (xs[((i * 5) + k)] - x[k]);
                v += ((w[i] * ps[(((i * 25) + (j * 5)) + k)]) + ((w[i] * dx) * dy));
            }
            p[((j * 5) + k)] = v;
            p[((k * 5) + j)] = v;
        }
    }
}

function lse(a, out, n) {
    let peak = a[0];
    for (let i = 1; i < n; i++) {
        if (a[i] > peak) {
            peak = a[i];
        }
    }
    let s = 0.0;
    for (let i = 0; i < n; i++) {
        s += Math.exp((a[i] - peak));
    }
    let z = Math.log(s);
    for (let i = 0; i < n; i++) {
        out[i] = ((a[i] - peak) - z);
    }
    return (peak + z);
}

function imm_work(ys, mats, out) {
    const x = new Float64Array([12.0, (-4.0), 0.8, 0.35, 0.08]);
    const states = new Float64Array(15);
    const covs = new Float64Array(75);
    const logmu = new Float64Array(3);
    const markov = new Float64Array(9);
    for (let i = 0; i < 3; i++) {
        copy_span(x, 0, states, (5 * i), 5);
        logmu[i] = Math.log((1.0 / 3.0));
        for (let j = 0; j < 5; j++) {
            covs[((25 * i) + (6 * j))] = 0.1;
        }
        for (let j = 0; j < 3; j++) {
            let v = 0.004;
            if (i == j) {
                v = 0.992;
            }
            markov[((i * 3) + j)] = Math.log(v);
        }
    }
    for (let t = 0; t < 2000; t++) {
        const projected = new Float64Array(3);
        const ll = new Float64Array(3);
        const post = new Float64Array(15);
        const cv = new Float64Array(75);
        const input = new Float64Array(3);
        const ln = new Float64Array(3);
        const w = new Float64Array(3);
        const f = new Float64Array(25);
        const y = new Float64Array(2);
        const pm = new Float64Array(25);
        const px = new Float64Array(5);
        const upd = new Float64Array(5);
        const pc = new Float64Array(25);
        const one = new Float64Array(1);
        copy_span(ys, (2 * t), y, 0, 2);
        let top = (-1e+300);
        for (let k = 0; k < 3; k++) {
            for (let j = 0; j < 3; j++) {
                input[j] = (logmu[j] + markov[((j * 3) + k)]);
            }
            projected[k] = lse(input, ln, 3);
            for (let j = 0; j < 3; j++) {
                w[j] = Math.exp(ln[j]);
            }
            mix(states, covs, w, px, pm);
            copy_span(mats, (25 * k), f, 0, 25);
            ekf(f, px, pm, one, y, upd, pc);
            copy_span(upd, 0, post, (5 * k), 5);
            copy_span(pc, 0, cv, (25 * k), 25);
            ll[k] = one[0];
            if (ll[k] > top) {
                top = ll[k];
            }
        }
        for (let i = 0; i < 3; i++) {
            input[i] = (projected[i] + (ll[i] - top));
        }
        out[2] += (top + lse(input, logmu, 3));
        for (let i = 0; i < 3; i++) {
            w[i] = Math.exp(logmu[i]);
        }
        mix(post, cv, w, px, pm);
        copy_span(post, 0, states, 0, 15);
        copy_span(cv, 0, covs, 0, 75);
        out[0] += px[0];
        out[1] += pm[0];
        out[3] += w[2];
    }
}

const mode = process.argv[2];
const data = new Float64Array(6000), config = new Float64Array(32000);
let run;
if (mode === 'ukf') {
    radar_fixture(data);
    run = v => radar_work(data, v);
} else if (mode === 'pf') {
    pf_fixture(data, config);
    run = v => pf_work(data, config, v);
} else if (mode === 'imm') {
    imm_fixture(data, config);
    run = v => imm_work(data, config, v);
} else { throw new Error('expected ukf, pf or imm'); }
const warm = new Float64Array(4), result = new Float64Array(4);
run(warm);
const start = process.hrtime.bigint();
run(result);
const elapsed = Number(process.hrtime.bigint() - start) / 1e6;
function quant(v) { return Array.from(v, x => Math.trunc(x*100000.0 + (x < 0 ? -0.5 : 0.5))).join(':'); }
const q = quant(result);
require(q === quant(warm));
console.log(`CHECK ${q} ${elapsed.toFixed(9)}`);
