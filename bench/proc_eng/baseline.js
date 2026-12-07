// Scalar reference. Keep numerical kernels in sync with baseline.py.
'use strict';
const { performance } = require('node:perf_hooks');

function reference(x, h) {
    return (((h * 127) + Math.trunc(((x * 100000.0) + 0.5))) % 2147483647);
}

function kval(a, temp, prop) {
    return Math.exp(((2.302585092994046 * prop[a]) - ((2.302585092994046 * prop[(a + 1)]) / (temp + prop[(a + 2)]))));
}

function bubble(x, row, temp, prop) {
    let lo = 320.0;
    let hi = (1600.0 / 4.2);
    for (let it = 0; it < 65; ++it) {
        let val = 0.0;
        let deriv = 0.0;
        for (let i = 0; i < 5; ++i) {
            let a = (i * 5);
            let den = (temp + prop[(a + 2)]);
            let y = (x[(row + i)] * kval(a, temp, prop));
            val = (val + y);
            deriv = (deriv + (y * (((2.302585092994046 * prop[(a + 1)]) / den) / den)));
        }
        let f = (val - 1.0);
        if (((Math.abs(f) < 4e-16) || (lo == hi) || (it == 64))) {
            return temp;
        }
        if ((f < 0.0)) {
            lo = temp;
        }
        if ((f > 0.0)) {
            hi = temp;
        }
        let z = (temp - (f / deriv));
        if (!((z > lo) && (z < hi))) {
            z = (lo + (0.5 * (hi - lo)));
        }
        if ((z == temp)) {
            return temp;
        }
        temp = z;
    }
    return temp;
}

function certified(x, y, ls, vs, feed) {
    let err = 0.0;
    for (let j = 0; j < 20; ++j) {
        let sx = 0.0;
        let sy = 0.0;
        for (let i = 0; i < 5; ++i) {
            let n = ((j * 5) + i);
            let inflow = 0.0;
            let outflow = (vs[1] * x[n]);
            let vf = 0.0;
            let vfout = 0.0;
            let f = 0.0;
            if ((j < 19)) {
                vf = (vs[(j + 1)] * y[(n + 5)]);
            }
            if ((j > 0)) {
                inflow = (ls[(j - 1)] * x[(n - 5)]);
                outflow = (ls[j] * x[n]);
                vfout = (vs[j] * y[n]);
            }
            if ((j == 9)) {
                f = feed[i];
            }
            err = Math.max(err, Math.abs(((inflow - outflow) + ((vf - vfout) + f))));
            sx = (sx + x[n]);
            sy = (sy + y[n]);
        }
        if (!((Math.abs((sx - 1.0)) < 5e-14) && (Math.abs((sy - 1.0)) < 5e-14))) {
            return 0;
        }
    }
    for (let i = 0; i < 5; ++i) {
        err = Math.max(err, Math.abs(((feed[i] - (0.43 * x[i])) - ((1.0 - 0.43) * x[(95 + i)]))));
    }
    if ((err < 8e-14)) {
        return 1;
    }
    return 0;
}

function column(index, h, prop) {
    let feed = new Float64Array(5).fill(0.0);
    let dz = ((index % 17) / 1000.0);
    feed[0] = (0.23 + dz);
    feed[1] = (0.18 - dz);
    feed[2] = 0.31;
    feed[3] = 0.19;
    feed[4] = 0.09;
    let xd = 0.43;
    let rr = (2.4 + ((index % 23) / 40.0));
    let x = new Float64Array(100).fill(0.0);
    let k = new Float64Array(100).fill(0.0);
    let y = new Float64Array(100).fill(0.0);
    let nx = new Float64Array(100).fill(0.0);
    let ts = new Float64Array(20).fill((320.0 + (0.5 * ((1600.0 / 4.2) - 320.0))));
    let hl = new Float64Array(20).fill(0.0);
    let hv = new Float64Array(20).fill(0.0);
    let ls = new Float64Array(20).fill(0.0);
    let vs = new Float64Array(20).fill(0.0);
    let cs = new Float64Array(20).fill(0.0);
    let ds = new Float64Array(20).fill(0.0);
    for (let i = 0; i < 100; ++i) {
        x[i] = feed[(i % 5)];
    }
    for (let it = 0; it < 4096; ++it) {
        for (let j = 0; j < 20; ++j) {
            let row = (j * 5);
            ts[j] = bubble(x, row, ts[j], prop);
            hl[j] = 0.0;
            hv[j] = 0.0;
            for (let i = 0; i < 5; ++i) {
                let n = (row + i);
                let a = (i * 5);
                k[n] = kval(a, ts[j], prop);
                y[n] = (x[n] * k[n]);
                let s = (prop[(a + 3)] * (ts[j] - 298.15));
                hl[j] = (hl[j] + (x[n] * s));
                hv[j] = (hv[j] + (y[n] * (s + prop[(a + 4)])));
            }
        }
        ls[0] = (xd * rr);
        vs[1] = (ls[0] + xd);
        for (let j = 1; j < 19; ++j) {
            let f = 0.0;
            let hf = 0.0;
            if ((j >= 9)) {
                f = 1.0;
            }
            if ((j == 9)) {
                hf = 0.095;
            }
            let off = (f - xd);
            vs[(j + 1)] = ((((vs[j] * hv[j]) - (ls[(j - 1)] * hl[(j - 1)])) + ((off * hl[j]) - hf)) / (hv[(j + 1)] - hl[j]));
            ls[j] = (vs[(j + 1)] + off);
        }
        ls[19] = (1.0 - xd);
        for (let i = 0; i < 5; ++i) {
            cs[0] = -k[(5 + i)];
            ds[0] = 0.0;
            for (let j = 1; j < 20; ++j) {
                let n = ((j * 5) + i);
                let low = -ls[(j - 1)];
                let up = 0.0;
                let source = 0.0;
                if ((j < 19)) {
                    up = -(vs[(j + 1)] * k[(n + 5)]);
                }
                if ((j == 9)) {
                    source = feed[i];
                }
                let den = ((ls[j] + (vs[j] * k[n])) - (low * cs[(j - 1)]));
                cs[j] = (up / den);
                ds[j] = ((source - (low * ds[(j - 1)])) / den);
            }
            let nxt = 0.0;
            for (let j = 19; j > -1; --j) {
                nxt = (ds[j] - (cs[j] * nxt));
                nx[((j * 5) + i)] = nxt;
            }
        }
        let defect = 0.0;
        for (let j = 0; j < 20; ++j) {
            let total = 0.0;
            let row = (j * 5);
            for (let i = 0; i < 5; ++i) {
                total = (total + nx[(row + i)]);
            }
            defect = Math.max(defect, Math.abs((total - 1.0)));
            for (let i = 0; i < 5; ++i) {
                let n = (row + i);
                nx[n] = (nx[n] / total);
            }
        }
        if (((defect < 2e-14) && (certified(x, y, ls, vs, feed) != 0))) {
            for (let i = 0; i < 100; ++i) {
                h = reference(x[i], h);
                h = reference(y[i], h);
            }
            for (let j = 0; j < 20; ++j) {
                h = reference((ts[j] / 1000.0), h);
                h = reference(ls[j], h);
                h = reference(vs[j], h);
            }
            h = reference((vs[1] * (hv[1] - hl[0])), h);
            h = reference((((ls[19] * hl[19]) - (ls[18] * hl[18])) + (vs[19] * hv[19])), h);
            return h;
        }
        for (let i = 0; i < 100; ++i) {
            x[i] = nx[i];
        }
    }
    return -1;
}

function ergun(eps, dp, rho, mu, u, length) {
    let solid = (1.0 - eps);
    let geom = ((solid / dp) / (eps * (eps * eps)));
    let a = (((150.0 * mu) / dp) * (solid * geom));
    let b = ((1.75 * rho) * geom);
    return (length * (u * (a + (b * u))));
}

function rates(order, t0, rise, cool, logda, drop, x, u, p2, d, off) {
    let temp = ((t0 + (rise * x)) + u);
    let tr = (temp / t0);
    let c = ((1.0 - x) * (Math.sqrt(p2) / tr));
    if ((order == 2)) {
        c = (c * c);
    }
    d[off] = (Math.exp((logda - (620.0 / temp))) * c);
    d[(off + 1)] = (cool * (295.0 - temp));
    d[(off + 2)] = (drop * tr);
}

function reactor(i, h) {
    let t0 = (310.0 + (i % 7));
    let rise = (120.0 + (i % 31));
    let a = (2.0 + ((i % 23) * 0.07));
    let tau = (1.2 + ((i % 13) * 0.04));
    let u0 = (0.12 + ((i % 17) * 0.004));
    let order = ((i % 2) + 1);
    let cool = (tau * 0.08);
    let logda = (Math.log(tau) + Math.log(a));
    let drop = (-2.0 * (3.0 * (ergun(0.4, 0.004, 3.0, 1.8e-05, u0, 1.0) / 480000.0)));
    let x = 0.0;
    let u = 0.0;
    let p = 1.0;
    let dt = (1.0 / 500.0);
    let hh = (dt * 0.5);
    let dd = (dt / 6.0);
    let d = new Float64Array(12).fill(0.0);
    for (let it = 0; it < 500; ++it) {
        rates(order, t0, rise, cool, logda, drop, x, u, p, d, 0);
        rates(order, t0, rise, cool, logda, drop, (x + (hh * d[0])), (u + (hh * d[1])), (p + (hh * d[2])), d, 3);
        rates(order, t0, rise, cool, logda, drop, (x + (hh * d[3])), (u + (hh * d[4])), (p + (hh * d[5])), d, 6);
        rates(order, t0, rise, cool, logda, drop, (x + (dt * d[6])), (u + (dt * d[7])), (p + (dt * d[8])), d, 9);
        x = (x + (dd * ((d[0] + d[9]) + (2.0 * (d[3] + d[6])))));
        u = (u + (dd * ((d[1] + d[10]) + (2.0 * (d[4] + d[7])))));
        p = (p + (dd * ((d[2] + d[11]) + (2.0 * (d[5] + d[8])))));
    }
    return reference(Math.sqrt(p), reference((((t0 + (rise * x)) + u) / 1000.0), reference(x, h)));
}

function decay(x) {
    if ((x < 0.0001)) {
        return (x * (1.0 + (x * (-0.5 + (x * (0.16666666666666666 + (x * -0.041666666666666664)))))));
    }
    return (1.0 - Math.exp(-x));
}

function packed(i, h) {
    let eps = (0.36 + ((i % 61) * 0.001));
    let dp = (0.002 + ((i % 79) * 5e-05));
    let rho = (1.1 + ((i % 41) * 0.025));
    let mu = (1.8e-05 + ((i % 23) * 5e-08));
    let u = (0.05 + ((i % 97) * 0.002));
    let loss = ergun(eps, dp, rho, mu, u, 2.5);
    let ar = ((((((9.81 * dp) * dp) * dp) * rho) * (2400.0 - rho)) / (mu * mu));
    let w = (0.0408 * ar);
    let re = (w / (33.7 + Math.sqrt((1135.69 + w))));
    let a = (0.6 + ((i % 81) * 0.01));
    let n = (2 + (i % 17));
    let frac = (n / (n + 1.0));
    if ((a != 1.0)) {
        let lh = Math.abs(Math.log1p((a - 1.0)));
        frac = (decay((n * lh)) / decay(((n + 1.0) * lh)));
        if ((a < 1.0)) {
            frac = (frac * a);
        }
    }
    return reference(frac, reference((re / 100.0), reference((loss / 10000.0), h)));
}

const prop = new Float64Array([5.0, 1600.0, 0.0, 0.002, 1.0, 4.8, 1600.0, 0.0, 0.0021, 1.05, 4.6, 1600.0, 0.0, 0.0022, 1.1, 4.4, 1600.0, 0.0, 0.0023, 1.15, 4.2, 1600.0, 0.0, 0.0024, 1.2]);
const work = process.argv[2];
const kernel = ({ mesh: column, pbr: reactor, packed })[work];
if (!kernel) throw new Error('unknown workload');
// Run at least 500 calls to the actual case kernel, not an empty synthetic loop.
let warm = 1;
for (let i = 0; i < 500; ++i) warm = kernel(i % 100, warm, prop);
if (warm < 0) throw new Error('warmup failed');
const n = work === 'packed' ? 50000 : 100;
const begin = performance.now();
let h = 1;
for (let i = 0; i < n; ++i) {
    h = kernel(i, h, prop);
    if (h < 0) throw new Error('MESH did not converge');
}
const elapsed = Math.round((performance.now() - begin) * 1000000);
console.log(`${work} ${elapsed} ${h}`);
