// Matched scalar FLRW, TOV and Voigt baselines. All numerical state is binary64.
"use strict";
const { performance } = require("node:perf_hooks");
function fail() { throw new Error("stellar integration budget exceeded"); }

const NODES = [
    0.1834346424956498, 0.525532409916329, 0.7966664774136267, 0.9602898564975363,
];
const WEIGHTS = [
    0.362683783378362, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763,
];
const COEF = [
    -3.700743415417188e-17, 3.908097080905041e-17, 8.913045359641251e-17, 4.336469876763116e-17,
    2.10357809007448e-17, 7.068313479639792e-20, 3.859105048166247e-16, 7.253797548522926e-16,
    -1.8792328220691556e-15, -5.239158595095343e-15, 9.527536360754516e-15, 4.2342555584235587e-14,
    -3.1933415962846563e-14, -3.227757310972546e-13, -9.65501738984251e-14, 2.2154187772000165e-12,
    3.4253340904418414e-12, -1.1935451266839411e-11, -4.386586767527037e-11, 2.162200234796574e-11,
    3.8794220773032034e-10, 5.775289855479109e-10, -2.015659927316155e-09, -9.596254713078844e-09,
    -6.3868099289015055e-09, 6.927000636026076e-08, 2.654949200687094e-07, 1.949433746724146e-07,
    -1.9445657790098968e-06, -9.475638240450828e-06, -1.905446161911202e-05, 1.7506316371117585e-05,
    0.0003078691364088904, 0.0014864991251956183, 0.005125813548225686, 0.014546837792237402,
    0.03586136998337668, 0.07895589553470005, 0.1578633044338047, 0.2897998907960481,
    0.49225702391399057, 0.7780624191484228, 1.149220464539778, 1.5913084691178003,
    2.0707599716742915, 2.5370484874446904, 2.9304498956237564, 3.194064589395071,
];

function lost(s) {
    if (s < 0.001) {
        return (s * (1.0 + (s * ((-0.5) + (s * (0.16666666666666666 + (s * ((-0.041666666666666664) + (s * 0.008333333333333333)))))))));
    }
    return (1.0 - Math.exp((-s)));
}

function inv_e2(s) {
    let od = (1.0 - ((0.31 + 9e-05) + 0.04));
    let p = (1.0 + (3.0 * ((-0.88) + 0.23)));
    return (1.0 / Math.sqrt(((((0.31 * Math.exp(s)) + (9e-05 * Math.exp((2.0 * s)))) + 0.04) + (od * Math.exp(((p * s) - ((3.0 * 0.23) * lost(s))))))));
}

function gauss(lo, hi) {
    let h = (0.5 * (hi - lo));
    let mid = (lo + h);
    let dc = 0.0;
    let tl = 0.0;
    let j = 0;
    while (j < 4) {
        let d = (h * NODES[j]);
        let l = (mid - d);
        let u = (mid + d);
        let a = inv_e2(l);
        let b = inv_e2(u);
        dc = (dc + (WEIGHTS[j] * (a + b)));
        tl = (tl + (WEIGHTS[j] * ((a * Math.exp((-l))) + (b * Math.exp((-u))))));
        j = (j + 1);
    }
    return [(h * dc), (h * tl)];
}

function integrate(lo, hi, d0, t0) {
    let mid = (lo + (0.5 * (hi - lo)));
    let a = gauss(lo, mid);
    let b = gauss(mid, hi);
    let dc = (a[0] + b[0]);
    let tl = (a[1] + b[1]);
    if ((Math.abs((d0 - dc)) <= (3e-15 * dc)) && (Math.abs((t0 - tl)) <= (3e-15 * tl))) {
        return [dc, tl];
    }
    let l = integrate(lo, mid, a[0], a[1]);
    let r = integrate(mid, hi, b[0], b[1]);
    return [(l[0] + r[0]), (l[1] + r[1])];
}

function hash_lane(h, v, scale) {
    const q = Math.trunc(v * scale + 0.25);
    return Math.imul(h ^ q, 16777619) >>> 0;
}

function catalog_row(i, h) {
    let z = (0.01 + (i / 3072.0));
    let a = (1.0 + z);
    let end = (Math.log(a) * (z / (a - 1.0)));
    let p = gauss(0.0, end);
    let q = integrate(0.0, end, p[0], p[1]);
    let chi = q[0];
    let u = (chi * (0.04 * chi));
    let x = Math.sqrt(u);
    let trans = 0.0;
    let shape = 0.0;
    if (u < 0.01) {
        trans = (chi * (1.0 + (u * (0.16666666666666666 + (u * (0.008333333333333333 + (u * (0.0001984126984126984 + (u * 2.7557319223985893e-06)))))))));
    } else {
        let em = Math.exp(x);
        trans = ((0.5 * (em - (1.0 / em))) / Math.sqrt(0.04));
    }
    if (x < 0.1) {
        shape = (0.3333333333333333 + (u * (0.06666666666666667 + (u * (0.006349206349206349 + (u * (0.0003527336860670194 + (u * 1.282667949334616e-05))))))));
    } else {
        let ev = Math.exp((2.0 * x));
        shape = (((0.5 * (ev - (1.0 / ev))) - (2.0 * x)) / (4.0 * (x * u)));
    }
    let dh = (299792.458 / 67.66);
    let dc = (dh * chi);
    let dm = (dh * trans);
    let dl = (a * dm);
    let vol = ((12.566370614359172 * (dc * (dc * dc))) * shape);
    let mag = (25.0 + (2.171472409516259 * Math.log(dl)));
    let t = (q[1] * (977.7922216807892 / 67.66));
    h = hash_lane(h, dc, 1000.0);
    h = hash_lane(h, dm, 1000.0);
    h = hash_lane(h, dl, 1000.0);
    h = hash_lane(h, (dm / a), 1000.0);
    h = hash_lane(h, mag, 1000000.0);
    h = hash_lane(h, vol, 1e-05);
    return hash_lane(h, t, 1000000.0);
}

function radial(r, th, v, sigma) {
    let u = Math.max(0.0, th);
    let sn = (2.0 * sigma);
    let r2 = (r * r);
    let dv = (r2 * (u * (1.0 + (sigma * u))));
    let den = (r2 * (1.0 - ((2.0 * sn) * (v / r))));
    let num = ((1.0 + (sn * u)) * (v + ((sigma * u) * (r2 * (r * u)))));
    return [((-num) / den), dv];
}

function deriv(x, y, v, sigma, theta0) {
    if (theta0 == 0.0) {
        return radial(x, y, v, sigma);
    }
    let s2 = (x * x);
    let p = radial(y, (theta0 * (s2 * s2)), v, sigma);
    let dr = (((4.0 * theta0) * (x * s2)) / p[0]);
    return [dr, (dr * p[1])];
}

function rk4(x, y, v, h, sigma, s) {
    let half = (0.5 * h);
    let mid = (x + half);
    let a = deriv(x, y, v, sigma, s);
    let b = deriv(mid, (y + (half * a[0])), (v + (half * a[1])), sigma, s);
    let c = deriv(mid, (y + (half * b[0])), (v + (half * b[1])), sigma, s);
    let d = deriv((x + h), (y + (h * c[0])), (v + (h * c[1])), sigma, s);
    return [(y + ((h / 6.0) * ((a[0] + d[0]) + (2.0 * (b[0] + c[0]))))), (v + ((h / 6.0) * ((a[1] + d[1]) + (2.0 * (b[1] + c[1])))))];
}

function rk_pair(x, y, v, h, sigma, s) {
    let half = (0.5 * h);
    let a = rk4(x, y, v, h, sigma, s);
    let b = rk4(x, y, v, half, sigma, s);
    let c = rk4((x + half), b[0], b[1], half, sigma, s);
    let dy = (c[0] - a[0]);
    let dv = (c[1] - a[1]);
    let e = Math.max((Math.abs(dy) / (1e-300 + Math.abs(c[0]))), (Math.abs(dv) / (1e-300 + Math.abs(c[1]))));
    return [(c[0] + (dy / 15.0)), (c[1] + (dv / 15.0)), e];
}

function star_row(i, h0) {
    let pc = (0.0001 + (i / 2048.0));
    let rho = Math.exp((Math.log(pc) / 2.0));
    let sigma = (pc / rho);
    let sn = (2.0 * sigma);
    let v3 = ((1.0 + sigma) / 3.0);
    let t2 = ((-0.5) * ((1.0 + sn) * (v3 + sigma)));
    let x = (0.0001 / Math.sqrt((1.0 - t2)));
    let x2 = (x * x);
    let y = (1.0 + (t2 * x2));
    let v = ((x * x2) * (v3 + (x2 * ((0.2 * t2) * (1.0 + sn)))));
    let h = (0.25 * x);
    let left = 65536;
    while ((y >= 0.125) && (left > 0)) {
        let hd = Math.min(h, (20.0 - x));
        let p = rk_pair(x, y, v, hd, sigma, 0.0);
        if ((p[2] > 4e-13) || (p[0] <= 0.0) || (p[0] > y) || (p[1] < v)) {
            h = (0.5 * hd);
        } else {
            x = (x + hd);
            y = p[0];
            v = p[1];
            h = ((p[2] < 1.25e-14) ? (2.0 * hd) : hd);
        }
        left = (left - 1);
    }
    let z = 1.0;
    h = 0.0625;
    while ((z > 0.0) && (left > 0)) {
        let d = Math.min(h, z);
        let q = rk_pair(z, x, v, (-d), sigma, y);
        if ((q[2] > 4e-13) || (q[0] < x) || (q[1] < v)) {
            h = (0.5 * d);
        } else {
            z = (z - d);
            x = q[0];
            v = q[1];
            h = ((q[2] < 1.25e-14) ? (2.0 * d) : d);
        }
        left = (left - 1);
    }
    if ((left == 0) || (x > 20.0)) {
        fail();
    }
    let a = (0.28209479177387814 * (Math.sqrt(sn) / Math.sqrt(rho)));
    h0 = hash_lane(h0, (a * x), 1000000.0);
    h0 = hash_lane(h0, (a * (sn * v)), 1000000.0);
    h0 = hash_lane(h0, ((2.0 * sn) * (v / x)), 1000000.0);
    h0 = hash_lane(h0, x, 1000000.0);
    return hash_lane(h0, v, 1000000.0);
}

function core(a, x) {
    let dr = (5.825901260487881 + a);
    let sw = (dr < x);
    let r = (sw ? ((-dr) / x) : ((-x) / dr));
    let u0 = (sw ? ((-1.0) / x) : (1.0 / dr));
    let den = (1.0 + (r * r));
    let ar = (sw ? ((u0 * r) / den) : (u0 / den));
    let ai = (sw ? ((-u0) / den) : (((-u0) * r) / den));
    let u = ((11.651802520975762 * ar) - 1.0);
    let v = (11.651802520975762 * ai);
    let p = 0.0;
    let q = 0.0;
    let i = 0;
    while (i < 48) {
        let s = ((v * p) + (u * q));
        p = (((u * p) - (v * q)) + COEF[i]);
        q = s;
        i = (i + 1);
    }
    let wr = ((p * ((ar * ar) - (ai * ai))) - (q * (2.0 * (ar * ai))));
    return Math.max(0.0, (0.5641895835477563 * (ar + (3.544907701811032 * wr))));
}

function wing(a, u) {
    let s = Math.max(a, u);
    let x = (u / s);
    let y = (a / s);
    let d = ((x * x) + (y * y));
    let b = ((x / d) / s);
    let a0 = ((y / d) / s);
    let w = (0.5 * ((b * b) - (a0 * a0)));
    let w0 = (-(a0 * (a0 * b)));
    let re = 1.0;
    let im = 0.0;
    let total = 1.0;
    let i = 1;
    while (i < 13) {
        let mul = ((2 * i) - 1);
        let p = (mul * ((re * w) - (im * w0)));
        let q = (mul * ((im * w) - (re * b)));
        re = p;
        im = q;
        total = (total + (p - (b * q)));
        i = (i + 1);
    }
    return (a0 * (0.5641895835477563 * total));
}

function spectrum_row(i, h) {
    let k = (1 + Math.trunc((i / 1000)));
    let a = (((k % 8) != 0) ? (k / 256.0) : k);
    let x = (((i % 2) == 0) ? ((i % 1000) / 80.0) : (i % 1000));
    let p = ((Math.max(a, x) > 12.0) ? wing(a, x) : core(a, x));
    return hash_lane(h, p, 10000000.0);
}

function catalog() {
    let h = 2166136261;
    let i = 0;
    while (i < 25000) {
        h = catalog_row(i, h);
        i = (i + 1);
    }
    return h;
}

function stars() {
    let h = 2166136261;
    let i = 0;
    while (i < 200) {
        h = star_row(i, h);
        i = (i + 1);
    }
    return h;
}

function spectrum() {
    let h = 2166136261;
    let i = 0;
    while (i < 100000) {
        h = spectrum_row(i, h);
        i = (i + 1);
    }
    return h;
}

const work = { catalog, stars, spectrum }[process.argv[2]];
const row = { catalog: catalog_row, stars: star_row, spectrum: spectrum_row }[process.argv[2]];
const size = { catalog: 25000, stars: 200, spectrum: 100000 }[process.argv[2]];
if (!work || !row) process.exit(2);
// Warm individual kernels at representative inputs, and the workload dispatch loop separately.
let warm = 2166136261;
for (let i = 0; i < 600; ++i) warm = row((i * 8171) % size, warm);
for (let i = 0; i < 3; ++i) warm ^= work();
if (!Number.isFinite(warm)) process.exit(2);
const start = performance.now();
const digest = work();
console.log(`${(performance.now() - start).toFixed(9)} ${digest}`);
