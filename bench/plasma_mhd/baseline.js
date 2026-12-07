// Scalar binary64 comparison arm. Math.imul implements a native uint32 digest.
'use strict';
const {performance} = require('node:perf_hooks');
const grid = () => Array.from({length: 401}, () => new Float64Array(7));
function hash_value(h, x) { return Math.imul(h ^ Math.trunc(x*1000000.0+0.25), 16777619) >>> 0; }
function fail() { throw new Error('nonphysical benchmark state or unconverged root'); }





const COEFF = [
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17,
    4.336469876763116e-17, 2.10357809007448e-17, 7.068313479639792e-20,
    3.859105048166247e-16, 7.253797548522926e-16, -1.8792328220691556e-15,
    -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14,
    2.2154187772000165e-12, 3.4253340904418414e-12, -1.1935451266839411e-11,
    -4.386586767527037e-11, 2.162200234796574e-11, 3.8794220773032034e-10,
    5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07,
    1.949433746724146e-07, -1.9445657790098968e-06, -9.475638240450828e-06,
    -1.905446161911202e-05, 1.7506316371117585e-05, 0.0003078691364088904,
    0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047,
    0.2897998907960481, 0.49225702391399057, 0.7780624191484228,
    1.149220464539778, 1.5913084691178003, 2.0707599716742915,
    2.5370484874446904, 2.9304498956237564, 3.194064589395071
];

function zero_row() {
    return [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0];
}

function dot(x, y, z, a, b, c) {
    return (((x * a) + (y * b)) + (z * c));
}

function encode(q) {
    const d = q[0];
    const e = ((q[6] + ((0.5 * d) * dot(q[1], q[2], q[3], q[1], q[2], q[3]))) + (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])));
    return [d, (d * q[1]), (d * q[2]), (d * q[3]), q[4], q[5], e];
}

function decode(q) {
    const d = q[0];
    const u = (q[1] / d);
    const v = (q[2] / d);
    const w = (q[3] / d);
    const p = ((q[6] - (0.5 * dot(u, v, w, q[1], q[2], q[3]))) - (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])));
    if ((!((d > 0.0) && (p > 0.0) && Number.isFinite(p)))) {
        fail();
    }
    return [d, u, v, w, q[4], q[5], p];
}

function fast(q) {
    const d = Math.sqrt(q[0]);
    const x = (0.75 / d);
    const y = (q[4] / d);
    const z = (q[5] / d);
    const aa = (2.0 * (q[6] / q[0]));
    const bt = ((y * y) + (z * z));
    const bb = ((x * x) + bt);
    const scale = Math.max(aa, bb);
    const a = (aa / scale);
    const b = (bb / scale);
    const diff = (a - b);
    const disc = Math.sqrt(((diff * diff) + (4.0 * (a * (bt / scale)))));
    return Math.max(Math.abs(x), (Math.sqrt(scale) * Math.sqrt((0.5 * ((a + b) + disc)))));
}

function pt(q) {
    return (q[6] + (0.5 * dot(0.75, q[4], q[5], 0.75, q[4], q[5])));
}

function flux(q, c, p) {
    const u = q[1];
    return [c[1], ((u * c[1]) + (p - 0.5625)), ((u * c[2]) - (0.75 * q[4])), ((u * c[3]) - (0.75 * q[5])), ((u * q[4]) - (0.75 * q[2])), ((u * q[5]) - (0.75 * q[3])), ((u * (c[6] + p)) - (0.75 * dot(u, q[2], q[3], 0.75, q[4], q[5])))];
}

function star(q, e, p, s, rm, sm, ps) {
    const u = q[1];
    const gap = (s - sm);
    const d = (rm / gap);
    const mg = (rm * gap);
    const den = (mg - 0.5625);
    let fv = 0.0;
    let fb = 1.0;
    if (((den != 0.0) && (Math.abs(den) >= (1e-12 * Math.max(Math.abs(mg), 0.5625))))) {
        fv = ((0.75 * (sm - u)) / den);
        fb = (1.0 + ((rm * (sm - u)) / den));
    }
    const v = (q[2] - (q[4] * fv));
    const w = (q[3] - (q[5] * fv));
    const y = (q[4] * fb);
    const z = (q[5] * fb);
    const es = ((((((s - u) * e) - (p * u)) + (ps * sm)) + (0.75 * (dot(u, q[2], q[3], 0.75, q[4], q[5]) - dot(sm, v, w, 0.75, y, z)))) / gap);
    return [d, sm, v, w, y, z, es];
}

function inner(l, r, left, a, b) {
    const sm = l[1];
    const q = (left ? l : r);
    const m = (left ? a : (-b));
    const den = (a + b);
    const v = ((((a * l[2]) + (b * r[2])) + (r[4] - l[4])) / den);
    const w = ((((a * l[3]) + (b * r[3])) + (r[5] - l[5])) / den);
    const y = ((((a * r[4]) + (b * l[4])) + ((a * b) * (r[2] - l[2]))) / den);
    const z = ((((a * r[5]) + (b * l[5])) + ((a * b) * (r[3] - l[3]))) / den);
    const e = (q[6] - (m * (dot(sm, q[2], q[3], 0.75, q[4], q[5]) - dot(sm, v, w, 0.75, y, z))));
    const d = q[0];
    return [d, (d * sm), (d * v), (d * w), y, z, e];
}

function fan_con(q) {
    const d = q[0];
    return [d, (d * q[1]), (d * q[2]), (d * q[3]), q[4], q[5], q[6]];
}

function jump(f, a, q, s) {
    let out = zero_row();
    for (let j = 0; j < 7; ++j) {
        out[j] = (f[j] + (s * (q[j] - a[j])));
    }
    return out;
}

function same_row(a, b) {
    for (let j = 0; j < 7; ++j) {
        if ((a[j] != b[j])) {
            return false;
        }
    }
    return true;
}

function hlld(l, r) {
    const ul = encode(l);
    const p0 = pt(l);
    const p1 = pt(r);
    if (same_row(l, r)) {
        return flux(l, ul, p0);
    }
    const ur = encode(r);
    const c = Math.max(fast(l), fast(r));
    const u = l[1];
    const v = r[1];
    const sl = (Math.min(u, v) - c);
    const sr = (Math.max(u, v) + c);
    const fl = flux(l, ul, p0);
    const fr = flux(r, ur, p1);
    if ((sl >= 0.0)) {
        return fl;
    }
    if ((sr <= 0.0)) {
        return fr;
    }
    const ml = (l[0] * (sl - u));
    const mr = (r[0] * (sr - v));
    const sm = ((((mr * v) - (ml * u)) + (p0 - p1)) / (mr - ml));
    const ps = (p0 + (ml * (sm - u)));
    const ql = star(l, ul[6], p0, sl, ml, sm, ps);
    const qr = star(r, ur[6], p1, sr, mr, sm, ps);
    if ((!((ql[0] > 0.0) && (qr[0] > 0.0)))) {
        let out = zero_row();
        const sa = (sr / (sr - sl));
        const sb = (sl / (sr - sl));
        for (let j = 0; j < 7; ++j) {
            out[j] = (((sa * fl[j]) - (sb * fr[j])) + ((sa * sl) * (ur[j] - ul[j])));
        }
        return out;
    }
    const a = Math.sqrt(ql[0]);
    const b = Math.sqrt(qr[0]);
    const left = (sm >= 0.0);
    const si = (left ? (sm - (0.75 / a)) : (sm + (0.75 / b)));
    const q = fan_con((left ? ql : qr));
    const f1 = jump((left ? fl : fr), (left ? ul : ur), q, (left ? sl : sr));
    if (((left && (si >= 0.0)) || ((!left) && (si <= 0.0)))) {
        return f1;
    }
    return jump(f1, q, inner(ql, qr, left, a, b), si);
}

function limited(l, c, r, sign) {
    const a = (c - l);
    const b = (r - c);
    if (((a > 0.0) && (b > 0.0))) {
        return (c + (sign * Math.min(Math.min(a, b), (0.25 * (a + b)))));
    }
    if (((a < 0.0) && (b < 0.0))) {
        return (c + (sign * Math.max(Math.max(a, b), (0.25 * (a + b)))));
    }
    return (c + 0.0);
}

function clamp_cell(i) {
    if ((i < 0)) {
        return 0;
    }
    if ((i >= 400)) {
        return 399;
    }
    return i;
}

function recon(g, i, sign) {
    const j = clamp_cell(i);
    const a = clamp_cell((i - 1));
    const b = clamp_cell((i + 1));
    let q = zero_row();
    for (let k = 0; k < 7; ++k) {
        q[k] = limited(g[a][k], g[j][k], g[b][k], sign);
    }
    if (((q[0] <= 0.0) || (q[6] <= 0.0))) {
        return g[j];
    }
    return q;
}

function prepare(u, out) {
    for (let i = 0; i < 400; ++i) {
        out[i] = decode(u[i]);
    }
}

function faces(q, out) {
    for (let i = 0; i < 401; ++i) {
        out[i] = hlld(recon(q, (i - 1), 1.0), recon(q, i, (-1.0)));
    }
}

function brio() {
    let u = grid();
    const q = grid();
    const mid = grid();
    const f = grid();
    const l = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0];
    const r = [0.125, 0.0, 0.0, 0.0, (-1.0), 0.0, 0.1];
    for (let i = 0; i < 400; ++i) {
        u[i] = encode(((i < 200) ? l : r));
    }
    const lam = (0.00025 / 0.0025);
    for (let _step = 0; _step < 250; ++_step) {
        prepare(u, q);
        faces(q, f);
        for (let i = 0; i < 400; ++i) {
            for (let j = 0; j < 7; ++j) {
                mid[i][j] = (u[i][j] + (lam * (f[i][j] - f[(i + 1)][j])));
            }
        }
        prepare(mid, q);
        faces(q, f);
        for (let i = 0; i < 400; ++i) {
            for (let j = 0; j < 7; ++j) {
                const e = (mid[i][j] + (lam * (f[i][j] - f[(i + 1)][j])));
                u[i][j] = ((0.5 * u[i][j]) + (0.5 * e));
            }
            decode(u[i]);
        }
    }
    let s = 2166136261;
    for (let i = 0; i < 400; ++i) {
        for (let j = 0; j < 7; ++j) {
            s = hash_value(s, u[i][j]);
        }
    }
    return s;
}

function cross(a, b, y, z) {
    return ((a * z) - (b * y));
}

function vay(s) {
    let x = s[3];
    let y = s[4];
    let z = s[5];
    let g = Math.sqrt((1.0 + dot(x, y, z, x, y, z)));
    const vx = (x / g);
    const vy = (y / g);
    const vz = (z / g);
    const grad = (0.015 * s[2]);
    const bx = (s[0] * (-grad));
    const by = (s[1] * (-grad));
    const bz = (1.0 + (grad * s[2]));
    let ax = cross(vy, vz, by, bz);
    let ay = cross(vz, vx, bz, bx);
    let az = cross(vx, vy, bx, by);
    const k = 0.00625;
    ax = (x + (k * (0.012 + (0.012 + ax))));
    ay = (y + (k * ((-0.008) + ((-0.008) + ay))));
    az = (z + (k * (0.005 + (0.005 + az))));
    let a = (k * bx);
    let b = (k * by);
    let c = (k * bz);
    const b2 = dot(a, b, c, a, b, c);
    const sigma = (0.5 * ((1.0 + dot(ax, ay, az, ax, ay, az)) - b2));
    let d = dot(ax, ay, az, a, b, c);
    const det = (b2 + (d * d));
    const root = Math.sqrt(((sigma * sigma) + det));
    g = Math.sqrt(((sigma < 0.0) ? (det / (root - sigma)) : (root + sigma)));
    a = (a / g);
    b = (b / g);
    c = (c / g);
    d = dot(ax, ay, az, a, b, c);
    const scale = (1.0 / (1.0 + dot(a, b, c, a, b, c)));
    x = (scale * ((ax + cross(ay, az, b, c)) + (a * d)));
    y = (scale * ((ay + cross(az, ax, c, a)) + (b * d)));
    z = (scale * ((az + cross(ax, ay, a, b)) + (c * d)));
    g = (1.0 / Math.sqrt((1.0 + dot(x, y, z, x, y, z))));
    return [(s[0] + (0.0125 * (x * g))), (s[1] + (0.0125 * (y * g))), (s[2] + (0.0125 * (z * g))), x, y, z];
}

function particle(i) {
    return [(((i % 17) - 8) / 32.0), (((i % 19) - 9) / 32.0), (((i % 23) - 11) / 16.0), (0.2 + ((i % 31) / 32.0)), (((i % 29) - 14) / 32.0), (0.3 + ((i % 37) / 32.0))];
}

function ensemble() {
    let h = 2166136261;
    for (let i = 0; i < 1000; ++i) {
        let s = particle(i);
        for (let _step = 0; _step < 500; ++_step) {
            s = vay(s);
        }
        for (let j = 0; j < 6; ++j) {
            h = hash_value(h, s[j]);
        }
    }
    return h;
}

function cdiv(x, y, a, b) {
    if ((Math.abs(a) < Math.abs(b))) {
        const r = (a / b);
        const u = (x / b);
        const v = (y / b);
        const s = (1.0 + (r * r));
        return [(((u * r) + v) / s), (((v * r) - u) / s)];
    }
    const r0 = (b / a);
    const u0 = (x / a);
    const v0 = (y / a);
    const s0 = (1.0 + (r0 * r0));
    return [((u0 + (v0 * r0)) / s0), ((v0 - (u0 * r0)) / s0)];
}

function upper(x, y) {
    const d = cdiv(1.0, 0.0, (5.825901260487881 + y), (-x));
    const a = d[0];
    const b = d[1];
    const u = ((11.651802520975762 * a) - 1.0);
    const v = (11.651802520975762 * b);
    let p = 0.0;
    let q = 0.0;
    for (let i = 0; i < 48; ++i) {
        const nr = (((u * p) - (v * q)) + COEFF[i]);
        q = ((v * p) + (u * q));
        p = nr;
    }
    const s = ((a * a) - (b * b));
    const t = (2.0 * (a * b));
    const wr = ((p * s) - (q * t));
    const wi = ((p * t) + (q * s));
    return [((-b) - (3.544907701811032 * wi)), (a + (3.544907701811032 * wr))];
}

function zeta(x, y) {
    if (((Math.abs(x) < 8.0) && (Math.abs(y) < 0.00390625))) {
        const a = upper(x, 0.0)[0];
        const b = (1.772453850905516 * Math.exp(((-x) * x)));
        let tr = ((2.0 * y) * (x * b));
        let ti = (((-2.0) * y) * (1.0 + (x * a)));
        let sr = (a + tr);
        let si = (b + ti);
        let pr = a;
        let pi = b;
        for (let n = 1; n < 11; ++n) {
            const scale = ((2.0 * y) / (n + 1));
            const ar = (scale * ((x * ti) + (y * pr)));
            const ai = (scale * ((y * pi) - (x * tr)));
            pr = tr;
            pi = ti;
            tr = ar;
            ti = ai;
            sr = (sr + ar);
            si = (si + ai);
        }
        return [sr, si];
    }
    const d = upper(x, Math.abs(y));
    if ((y == 0.0)) {
        return [d[0], (1.772453850905516 * Math.exp(((-x) * x)))];
    }
    if ((y < 0.0)) {
        const ex = ((Math.abs(y) - Math.abs(x)) * (Math.abs(y) + Math.abs(x)));
        const angle = ((-2.0) * (x * y));
        const amp = (3.544907701811032 * Math.exp(ex));
        return [(d[0] + (amp * (-Math.sin(angle)))), ((amp * Math.cos(angle)) - d[1])];
    }
    return d;
}

function jet(x, y) {
    const z = zeta(x, y);
    const r = (1.0 + ((x * z[0]) - (y * z[1])));
    const i = ((x * z[1]) + (y * z[0]));
    return [r, i, (z[0] - (2.0 * ((x * r) - (y * i)))), (z[1] - (2.0 * ((x * i) + (y * r))))];
}

function root(k) {
    const k2 = (k * k);
    const a = (0.7071067811865475 / k);
    let x = Math.sqrt((1.0 + (3.0 * k2)));
    let y = ((-0.85) * k2);
    for (let _step = 0; _step < 49; ++_step) {
        const f = jet((x * a), (y * a));
        const r = (k2 + f[0]);
        const i = f[1];
        const dx = cdiv(r, i, (a * f[2]), (a * f[3]));
        if (((y <= 0.0) && ((Math.abs(r) + Math.abs(i)) < (9e-14 * k2)) && (Math.abs(dx[0]) < (x * 2e-13)))) {
            if (((dx[1] == 0.0) || (Math.abs(dx[1]) < (1e-09 * Math.abs(y))) || ((y < (-1e-12)) && (Math.abs(dx[1]) < 1e-15)))) {
                return [x, y];
            }
        }
        const drift = (Math.abs(dx[0]) + Math.abs(dx[1]));
        const radius = (0.5 * x);
        const s = ((drift > radius) ? (radius / drift) : 1.0);
        x = (x - (dx[0] * s));
        y = (y - (dx[1] * s));
    }
    fail();
    return [0.0, 0.0];
}

function dispersion() {
    let h = 2166136261;
    for (let i = 0; i < 20000; ++i) {
        const x = (((i % 257) - 128) / 32.0);
        const y = (((Math.trunc(i / 257) % 47) - 20) / 10.0);
        const z = zeta(x, y);
        h = hash_value(hash_value(h, z[0]), z[1]);
    }
    for (let i = 0; i < 200; ++i) {
        const w = root((0.16 + (i * 0.004)));
        h = hash_value(hash_value(h, w[0]), w[1]);
    }
    return h;
}


const name = process.argv[2];
const work = {brio, vay: ensemble, disp: dispersion}[name];
if (!work) process.exit(2);
// Warm each hot kernel 600 times, then warm the complete measured dispatch.
if (name === 'brio') {
    const left = [1,0,0,0,1,0,1], right = [0.125,0,0,0,-1,0,0.1];
    for (let i=0; i<600; i++) hlld(left, right);
} else if (name === 'vay') {
    for (let i=0; i<600; i++) vay(particle(i));
} else {
    for (let i=0; i<600; i++) { zeta((i%31-15)/8, -0.5); root(0.16+(i%200)*0.004); }
}
work();
const start = performance.now();
const checksum = work();
console.log(`${(performance.now()-start).toFixed(9)} ${checksum}`);
