// Reference arm: dense GGA, subdivided GL8, and modified Picard/Thomas in float64.
'use strict';
const {performance} = require('node:perf_hooks');

function checkCondition(ok) {
    if (!ok) throw new Error('hydrology reference did not converge');
}

function mix(h, x) {
    return (((h * 65599) + Math.trunc((0.5 + (1000000.0 * (x + 1000.0))))) % 1000000007);
}

function lanes(h, a, n) {
    let v = h;
    for (let i = 0; i < n; ++i) {
        v = mix(v, a[i]);
    }
    return v;
}

function nodes(d, step) {
    let hour = step;
    if (step >= 25) {
        hour = (49 - step);
    }
    for (let i = 1; i < 63; ++i) {
        d[i] = ((0.001 + (2e-05 * (i % 9))) * (0.85 + (0.02 * hour)));
    }
}

function edge_setup(ends, geom) {
    let k = 0;
    for (let i = 0; i < 64; ++i) {
        if ((i % 8) < 7) {
            ends[(2 * k)] = i;
            ends[((2 * k) + 1)] = (i + 1);
            geom[(2 * k)] = 150.0;
            geom[((2 * k) + 1)] = 0.2;
            k = (k + 1);
        }
        if (i < 56) {
            ends[(2 * k)] = i;
            ends[((2 * k) + 1)] = (i + 8);
            geom[(2 * k)] = 180.0;
            geom[((2 * k) + 1)] = 0.18;
            k = (k + 1);
        }
    }
}

function hazen_g(geom, k, q) {
    return (((10.67 * geom[(2 * k)]) / (Math.pow(130.0, 1.852) * Math.pow(geom[((2 * k) + 1)], 4.871))) * Math.pow(Math.abs(q), 0.852));
}

function audit(ends, geom, demand, h, q, err) {
    let accum = new Float64Array(64);
    err[0] = 0.0;
    err[1] = 0.0;
    for (let k = 0; k < 112; ++k) {
        let i = ends[(2 * k)];
        let j = ends[((2 * k) + 1)];
        let flow = q[k];
        let e = Math.abs(((hazen_g(geom, k, flow) * flow) - (h[i] - h[j])));
        checkCondition(Number.isFinite(e));
        if (e > err[1]) {
            err[1] = e;
        }
        accum[i] = (accum[i] + flow);
        accum[j] = (accum[j] - flow);
    }
    for (let i = 1; i < 63; ++i) {
        let e = Math.abs((accum[i] + demand[i]));
        checkCondition(Number.isFinite(e));
        if (e > err[0]) {
            err[0] = e;
        }
    }
}

function root(parent, start) {
    let i = start;
    while (parent[i] != i) {
        i = parent[i];
    }
    return i;
}

function certify(ends) {
    let parent = new Int32Array(65);
    for (let i = 1; i < 63; ++i) {
        parent[i] = i;
    }
    parent[0] = 64;
    parent[63] = 64;
    parent[64] = 64;
    for (let k = 0; k < 112; ++k) {
        let a = root(parent, ends[(2 * k)]);
        let b = root(parent, ends[((2 * k) + 1)]);
        if (a < b) {
            parent[a] = b;
        } else {
            parent[b] = a;
        }
    }
    for (let i = 0; i < 64; ++i) {
        checkCondition((root(parent, i) == 64));
    }
}

function stamp(ends, geom, demand, h, q, a) {
    a[0] = 1.0;
    a[((63 * 65) + 63)] = 1.0;
    for (let i = 1; i < 63; ++i) {
        a[((i * 65) + 64)] = (-demand[i]);
    }
    for (let k = 0; k < 112; ++k) {
        let i = ends[(2 * k)];
        let j = ends[((2 * k) + 1)];
        let flow = q[k];
        let g = hazen_g(geom, k, flow);
        let slope = (1.852 * g);
        if (slope < 1e-10) {
            slope = 1e-10;
        }
        let w = (1.0 / slope);
        let v = (flow - (w * ((g * flow) - (h[i] - h[j]))));
        a[(4160 + (2 * k))] = w;
        a[(4161 + (2 * k))] = v;
        if ((i != 0) && (i != 63)) {
            a[((i * 65) + i)] = (a[((i * 65) + i)] + w);
            a[((i * 65) + 64)] = (a[((i * 65) + 64)] - v);
        }
        if ((j != 0) && (j != 63)) {
            a[((j * 65) + j)] = (a[((j * 65) + j)] + w);
            a[((j * 65) + 64)] = (a[((j * 65) + 64)] + v);
        }
        if ((i != 0) && (i != 63) && (j != 0) && (j != 63)) {
            a[((i * 65) + j)] = (a[((i * 65) + j)] - w);
            a[((j * 65) + i)] = (a[((j * 65) + i)] - w);
        }
    }
}

function subrow(a, dst, src, n, f) {
    for (let i = 0; i < n; ++i) a[dst + i] -= f * a[src + i];
}

function schur(a, dh) {
    for (let k = 0; k < 64; ++k) {
        let off = ((k * 65) + k);
        let p = a[off];
        checkCondition(((p > 0.0) && Number.isFinite(p)));
        for (let row = (k + 1); row < 64; ++row) {
            let dst = ((row * 65) + k);
            let f = (a[dst] / p);
            if (f != 0.0) {
                subrow(a, (dst + 1), (off + 1), (64 - k), f);
            }
        }
    }
    let i = 63;
    while (i >= 0) {
        let off = (i * 65);
        let v = a[(off + 64)];
        for (let j = (i + 1); j < 64; ++j) {
            v = (v - (a[(off + j)] * dh[j]));
        }
        dh[i] = (v / a[(off + i)]);
        i = (i - 1);
    }
}

function pipe_step(ends, geom, d, h, q) {
    let nh = new Float64Array(64);
    let nq = new Float64Array(112);
    let err = new Float64Array(2);
    for (let i = 0; i < 64; ++i) {
        h[i] = 60.0;
    }
    h[0] = 61.0;
    h[63] = 58.0;
    for (let k = 0; k < 112; ++k) {
        q[k] = 0.001;
    }
    audit(ends, geom, d, h, q, err);
    for (let it = 0; it < 201; ++it) {
        let a = new Float64Array(4384);
        stamp(ends, geom, d, h, q, a);
        certify(ends);
        if ((err[0] < 2e-13) && (err[1] < 2e-13)) {
            return;
        }
        checkCondition((it < 200));
        let dh = new Float64Array(64);
        schur(a, dh);
        let scale = 1.0;
        let prev = (err[0] + err[1]);
        for (let trial = 0; trial < 25; ++trial) {
            checkCondition((trial < 24));
            for (let i = 0; i < 64; ++i) {
                nh[i] = (h[i] + (scale * dh[i]));
            }
            for (let k = 0; k < 112; ++k) {
                let i = ends[(2 * k)];
                let j = ends[((2 * k) + 1)];
                let fresh = (a[(4161 + (2 * k))] + (a[(4160 + (2 * k))] * (dh[i] - dh[j])));
                nq[k] = (q[k] + (scale * (fresh - q[k])));
            }
            audit(ends, geom, d, nh, nq, err);
            if ((err[0] + err[1]) < prev) {
                for (let i = 0; i < 64; ++i) {
                    h[i] = nh[i];
                }
                for (let k = 0; k < 112; ++k) {
                    q[k] = nq[k];
                }
                break;
            }
            scale = (scale * 0.5);
        }
    }
    checkCondition(false);
}

function pipe() {
    let ends = new Int32Array(224);
    let geom = new Float64Array(224);
    edge_setup(ends, geom);
    let a = new Float64Array(64);
    let b = new Float64Array(112);
    let d = new Float64Array(64);
    let ck = 0;
    for (let i = 0; i < 50; ++i) {
        nodes(d, i);
        pipe_step(ends, geom, d, a, b);
        ck = lanes(lanes(ck, a, 64), b, 112);
    }
    return ck;
}

function exp_offset(s) {
    if (Math.abs(s) < 0.015625) {
        return (s * (1.0 + (s * (0.5 + (s * (0.16666666666666666 + (s * (0.041666666666666664 + (s * (0.008333333333333333 + (s * (0.001388888888888889 + (s * 0.0001984126984126984)))))))))))));
    }
    return (Math.exp(s) - 1.0);
}

function density(g, s) {
    let delta = 0.0;
    if (Math.abs(s) < 1.0) {
        let v = exp_offset(s);
        delta = (v * ((g[0] - g[1]) + (g[1] * (v / (1.0 + v)))));
    } else {
        delta = ((Math.exp((g[2] + s)) + Math.exp((g[3] - s))) - g[4]);
    }
    return Math.exp((-delta));
}

function quad_pair(g, c, h, x, w) {
    let d = (h * x);
    return (w * (density(g, (c - d)) + density(g, (c + d))));
}

function gauss8(g, a, b) {
    let c = (0.5 * (a + b));
    let v = (0.5 * (b - a));
    return (v * (((quad_pair(g, c, v, 0.1834346424956498, 0.362683783378362) + quad_pair(g, c, v, 0.525532409916329, 0.3137066458778873)) + quad_pair(g, c, v, 0.7966664774136267, 0.2223810344533745)) + quad_pair(g, c, v, 0.9602898564975363, 0.1012285362903763)));
}

function adaptive(g, lo, hi, whole, tol, depth) {
    let mid = (0.5 * (lo + hi));
    let p = gauss8(g, lo, mid);
    let q = gauss8(g, mid, hi);
    let two = (p + q);
    if (Math.abs((two - whole)) <= (tol + (4e-15 * Math.abs(two)))) {
        return two;
    }
    checkCondition((depth > 0));
    return (adaptive(g, lo, mid, p, (0.5 * tol), (depth - 1)) + adaptive(g, mid, hi, q, (0.5 * tol), (depth - 1)));
}

function hantush(u, rho) {
    let half = (rho * 0.5);
    let a = half;
    let b = half;
    if (u > half) {
        a = u;
        b = (half * (half / a));
    }
    let peak = (a + b);
    if (peak > 745.1332191019412) {
        return 0.0;
    }
    let lh = (Math.log(rho) - 0.6931471805599453);
    let la = lh;
    let lb = lh;
    if (u > half) {
        la = Math.log(u);
        lb = ((2.0 * lh) - la);
    }
    let g = new Float64Array([a, b, la, lb, peak]);
    let cut = (peak + 42.0);
    let lhi = Math.log((0.5 * (cut + Math.sqrt(((cut - rho) * (cut + rho))))));
    let lo = (lb - lhi);
    let hi = (lhi - la);
    if (u > 0.0) {
        let start = (Math.log(u) - la);
        if (start > lo) {
            lo = start;
        }
    }
    let acc = 0.0;
    let err = 0.0;
    while (lo < hi) {
        let right = (lo + 2.0);
        if (right > hi) {
            right = hi;
        }
        let y = (adaptive(g, lo, right, gauss8(g, lo, right), 2e-17, 14) - err);
        let sum_next = (acc + y);
        err = ((sum_next - acc) - y);
        acc = sum_next;
        lo = right;
    }
    if (peak > 700.0) {
        return Math.exp((Math.log(acc) - peak));
    }
    return (Math.exp((-peak)) * acc);
}

function well() {
    let rows = new Float64Array([55.0, 130.0, 0.004, 0.0, (-80.0), (-30.0), 0.006, 15.0, 110.0, 220.0, 0.005, 30.0]);
    let ck = 0;
    for (let i = 0; i < 5000; ++i) {
        let x = (0.25 + (2.0 * (i % 100)));
        let y = (0.75 + (2.0 * Math.trunc((i / 100))));
        let total = 0.0;
        let err = 0.0;
        for (let j = 0; j < 3; ++j) {
            let off = (4 * j);
            let dx = (x - rows[off]);
            let dy = (y - rows[(off + 1)]);
            let d2 = ((dx * dx) + (dy * dy));
            let u = ((d2 / (1200.0 - rows[(off + 3)])) * ((0.25 * 0.0015) / 0.02));
            let v = ((((rows[(off + 2)] / 0.02) * 0.07957747154594767) * hantush(u, (0.007 * Math.sqrt(d2)))) - err);
            let nxt = (total + v);
            err = ((nxt - total) - v);
            total = nxt;
        }
        ck = mix(ck, total);
    }
    return ck;
}

function log1p_small(x) {
    let y = (1.0 + x);
    if (y == 1.0) {
        return x;
    }
    return (Math.log(y) * (x / (y - 1.0)));
}

function minus_exp(x) {
    if (x < 0.001) {
        return (x * (1.0 - (x * (0.5 - (x * (0.16666666666666666 - (x * (0.041666666666666664 - (x * (0.008333333333333333 - (x * 0.001388888888888889)))))))))));
    }
    return (1.0 - Math.exp((-x)));
}

function retention(psi, p, i) {
    if (psi >= 0.0) {
        p[i] = 0.41;
        p[(i + 1)] = 1e-05;
        p[(i + 2)] = 0.0;
        return;
    }
    let n = 2.2;
    let m = ((n - 1.0) / n);
    let lp = Math.log((-psi));
    let u = (n * (Math.log(2.4) + lp));
    let z = log1p_small(Math.exp((-Math.abs(u))));
    let wet = z;
    let dry = z;
    if (u > 0.0) {
        wet = (u + z);
    }
    if (u < 0.0) {
        dry = (z - u);
    }
    let lse = ((-m) * wet);
    let se = Math.exp(lse);
    let d = (0.41 - 0.065);
    let shape = minus_exp((m * dry));
    p[i] = (0.065 + (d * se));
    p[(i + 1)] = ((1e-05 * Math.sqrt(se)) * (shape * shape));
    p[(i + 2)] = (d * Math.exp(((Math.log((n - 1.0)) + lse) - (dry + lp))));
}

function face(ka, kb, a, b, dz, f, i) {
    let g = (((0.5 * ka) + (0.5 * kb)) / dz);
    f[i] = ((-g) * ((b - a) + dz));
    f[(i + 1)] = g;
}

function richards_step(x, flux) {
    let base = new Float64Array(300);
    let prop = new Float64Array(300);
    let f = new Float64Array(202);
    let tri = new Float64Array(200);
    let boundary = new Float64Array(3);
    for (let k = 0; k < 100; ++k) {
        retention(x[k], base, (k * 3));
    }
    for (let it = 0; it < 201; ++it) {
        for (let k = 0; k < 100; ++k) {
            retention(x[k], prop, (k * 3));
        }
        for (let i = 1; i < 100; ++i) {
            face(prop[((3 * i) - 2)], prop[((3 * i) + 1)], x[(i - 1)], x[i], 0.02, f, (2 * i));
        }
        retention((-0.2), boundary, 0);
        face(prop[298], boundary[1], x[99], (-0.2), 0.01, f, 200);
        let stored = 0.0;
        let err = 0.0;
        let local = 0.0;
        for (let i = 0; i < 100; ++i) {
            let dv = ((prop[(3 * i)] - base[(3 * i)]) * 0.02);
            let e = Math.abs((dv - (2.0 * (f[(2 * i)] - f[((2 * i) + 2)]))));
            if (e > local) {
                local = e;
            }
            let y = (dv - err);
            let nxt = (stored + y);
            err = ((nxt - stored) - y);
            stored = nxt;
        }
        if ((Math.abs((stored - (2.0 * (f[0] - f[200])))) < 1e-13) && (local < 1e-13)) {
            for (let i = 0; i < 101; ++i) {
                flux[i] = f[(2 * i)];
            }
            return;
        }
        checkCondition((it < 200));
        let prev_g = 0.0;
        let prev_x = 0.0;
        for (let i = 0; i < 100; ++i) {
            let j = (2 * i);
            let k = (3 * i);
            let gl = f[(j + 1)];
            let gu = f[(j + 3)];
            let rhs = ((f[j] - f[(j + 2)]) - (0.01 * (prop[k] - base[k])));
            let diag = (((0.01 * prop[(k + 2)]) + gu) + (gl * (1.0 - prev_g)));
            checkCondition(((diag > 0.0) && Number.isFinite(diag)));
            prev_x = ((rhs + (gl * prev_x)) / diag);
            prev_g = (gu / diag);
            if (i == 99) {
                prev_g = 0.0;
            }
            tri[j] = prev_g;
            tri[(j + 1)] = prev_x;
        }
        let i = 99;
        let nxt = 0.0;
        while (i >= 0) {
            nxt = (tri[((2 * i) + 1)] + (tri[(2 * i)] * nxt));
            x[i] = (x[i] + nxt);
            i = (i - 1);
        }
    }
    checkCondition(false);
}

function richards() {
    let p = new Float64Array(100);
    let q = new Float64Array(101);
    for (let i = 0; i < 100; ++i) {
        p[i] = (-0.5);
    }
    let ck = 0;
    for (let _i = 0; _i < 500; ++_i) {
        richards_step(p, q);
        ck = lanes(lanes(ck, p, 100), q, 101);
    }
    return ck;
}

const name = process.argv[2];
const work = {pipe, well, richards}[name];
// Ten grids are 500 GGA solves; one column is 500 implicit solves and one well grid is 5,000 queries.
let warm;
for (let i = 0; i < (name === 'pipe' ? 10 : 1); ++i) warm = work();
const start = performance.now();
const check = work();
const elapsed = Math.round((performance.now() - start) * 1e6);
checkCondition(check === warm);
console.log(name, elapsed, check);
