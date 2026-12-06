// Scalar typed-array reference for the rational CAD benchmark.
'use strict';
const N = 4096, EVALS = 16384, MASK = 4294967295, SEED = 2166136261;
const BEZIER = new Float64Array([0, 0, 0, 0, 1, 1, 1, 1]);
const DU = [0, 1, 0, 2, 1, 0], DV = [0, 0, 1, 0, 1, 2];

function term(x, a, d) {
    return (((d === 0.0) || (a === 0.0)) ? 0.0 : ((x / d) * a));
}

function basis(k, n, u, order, out) {
    let lo = 3;
    let hi = n;
    while (((hi - lo) > 1)) {
        let mid = Math.trunc((lo + hi) / 2);
        if (((u === k[n]) ? (k[mid] < u) : (k[mid] <= u))) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let first = (lo - 3);
    for (let i = 0; i < (4 * (order + 1)); i++) {
        out[i] = 0.0;
    }
    out[3] = 1.0;
    for (let d = 1; d < 4; d++) {
        for (let j = Math.min(d, order); j > -(1); j--) {
            let src = (4 * ((j === 0) ? 0 : (j - 1)));
            for (let t = (3 - d); t < 4; t++) {
                let i = (first + t);
                let left = ((t === (3 - d)) ? 0.0 : out[(src + t)]);
                let right = ((t === 3) ? 0.0 : out[((src + t) + 1)]);
                let x = k[i];
                let y = k[(i + 1)];
                let a = k[(i + d)];
                let z = k[((i + d) + 1)];
                let val = ((j === 0) ? (term((u - x), left, (a - x)) + term((z - u), right, (z - y))) : (term(d, left, (a - x)) - term(d, right, (z - y))));
                out[((4 * j) + t)] = val;
            }
        }
    }
    return first;
}

function contract(b, h, row, lane, step) {
    if ((row !== 0)) {
        let x = h[lane];
        if (((x === h[(lane + step)]) && (x === h[(lane + (2 * step))]) && (x === h[(lane + (3 * step))]))) {
            return 0.0;
        }
    }
    let total = 0.0;
    for (let i = 0; i < 4; i++) {
        let a = b[((4 * row) + i)];
        if ((a !== 0.0)) {
            total = (total + (a * h[(lane + (i * step))]));
        }
    }
    return total;
}

// Fixed scratch per sequential call site, analogous to the native arms' stack arrays.
const basisU = new Float64Array(12), basisV = new Float64Array(12);
const tensorMid = new Float64Array(48), tensorJet = new Float64Array(24);

function surface(h, u, v, order, d) {
    const bu = basisU, bv = basisV, mid = tensorMid, jet = tensorJet;
    basis(BEZIER, 4, u, order, bu);
    basis(BEZIER, 4, v, order, bv);
    for (let b = 0; b < (order + 1); b++) {
        for (let j = 0; j < 16; j++) {
            mid[((16 * b) + j)] = contract(bv, h, b, ((16 * Math.trunc(j / 4)) + (j % 4)), 4);
        }
    }
    let blocks = ((order === 0) ? 1 : 6);
    for (let i = 0; i < blocks; i++) {
        for (let c = 0; c < 4; c++) {
            jet[((4 * i) + c)] = contract(bu, mid, DU[i], ((16 * DV[i]) + c), 4);
        }
    }
    for (let i = 0; i < blocks; i++) {
        for (let c = 0; c < 3; c++) {
            let a = jet[((4 * i) + c)];
            if ((i > 0)) {
                a = (a - (jet[((4 * i) + 3)] * d[c]));
            }
            if ((i === 3)) {
                a = (a - ((2.0 * jet[7]) * d[(3 + c)]));
            }
            if ((i === 4)) {
                a = (a - (jet[7] * d[(6 + c)]));
                a = (a - (jet[11] * d[(3 + c)]));
            }
            if ((i === 5)) {
                a = (a - ((2.0 * jet[11]) * d[(6 + c)]));
            }
            d[((3 * i) + c)] = (a / jet[3]);
        }
    }
}

function dot(x, y, z, v, i) {
    return (((x * v[i]) + (y * v[(i + 1)])) + (z * v[(i + 2)]));
}

function jetdot(d, i, j) {
    return dot(d[i], d[(i + 1)], d[(i + 2)], d, j);
}

function norm(x, y, z) {
    return Math.sqrt((((x * x) + (y * y)) + (z * z)));
}

function distance(p, a, q, b) {
    return norm((p[a] - q[b]), (p[(a + 1)] - q[(b + 1)]), (p[(a + 2)] - q[(b + 2)]));
}

function forms(d, o) {
    let lu = norm(d[3], d[4], d[5]);
    let lv = norm(d[6], d[7], d[8]);
    let x = (d[3] / lu);
    let y = (d[4] / lu);
    let z = (d[5] / lu);
    let a = (d[6] / lv);
    let b = (d[7] / lv);
    let c = (d[8] / lv);
    let nx = ((y * c) - (z * b));
    let ny = ((z * a) - (x * c));
    let nz = ((x * b) - (y * a));
    let n = norm(nx, ny, nz);
    nx = (nx / n);
    ny = (ny / n);
    nz = (nz / n);
    o[0] = nx;
    o[1] = ny;
    o[2] = nz;
    o[3] = jetdot(d, 3, 3);
    o[4] = jetdot(d, 3, 6);
    o[5] = jetdot(d, 6, 6);
    o[6] = (0.0 - dot(nx, ny, nz, d, 9));
    o[7] = (0.0 - dot(nx, ny, nz, d, 12));
    o[8] = (0.0 - dot(nx, ny, nz, d, 15));
    let aa = ((o[6] / lu) / lu);
    let bb = ((o[7] / lu) / lv);
    let cc = ((o[8] / lv) / lv);
    let co = ((o[4] / lu) / lv);
    let den = (n * n);
    o[9] = (((aa * cc) - (bb * bb)) / den);
    o[10] = ((0.5 * ((aa + cc) - (2.0 * (bb * co)))) / den);
}

function clamp(x) {
    return ((x < 0.0) ? 0.0 : ((x > 1.0) ? 1.0 : x));
}

function locked(x, g) {
    return (((x === 0.0) && (g > 0.0)) || ((x === 1.0) && (g < 0.0)));
}

function project_local(h, q, i, start_distance, out) {
    let u = (Math.trunc(i / 5) / 4.0);
    let v = ((i % 5) / 4.0);
    let best = start_distance;
    let p = new Float64Array(3);
    let d = new Float64Array(18);
    for (let _it = 0; _it < 32; _it++) {
        surface(h, u, v, 2, d);
        let x = (d[0] - q[0]);
        let y = (d[1] - q[1]);
        let z = (d[2] - q[2]);
        let gu = dot(x, y, z, d, 3);
        let gv = dot(x, y, z, d, 6);
        let e = jetdot(d, 3, 3);
        let f = jetdot(d, 3, 6);
        let g = jetdot(d, 6, 6);
        let h0 = (e + dot(x, y, z, d, 9));
        let h1 = (f + dot(x, y, z, d, 12));
        let h2 = (g + dot(x, y, z, d, 15));
        let lu = locked(u, gu);
        let lv = locked(v, gv);
        let good = ((h0 > 0.0) && (h2 > 0.0) && (((h0 * h2) - (h1 * h1)) > 0.0));
        let damp = (1e-08 * (e + g));
        let aa = (good ? h0 : (e + damp));
        let bb = (good ? h1 : f);
        let cc = (good ? h2 : (g + damp));
        let det = ((aa * cc) - (bb * bb));
        let du = (lu ? 0.0 : (lv ? (gu / aa) : (((cc * gu) - (bb * gv)) / det)));
        let dv = (lv ? 0.0 : (lu ? (gv / cc) : (((aa * gv) - (bb * gu)) / det)));
        let eps = 8.881784197001252e-16;
        let resolved = ((du >= -(eps)) && (du <= eps) && (dv >= -(eps)) && (dv <= eps));
        if ((!(Number.isFinite(du)) || !(Number.isFinite(dv)) || resolved)) {
            break;
        }
        let moved = false;
        for (let _j = 0; _j < 16; _j++) {
            let nu = clamp((u - du));
            let nv = clamp((v - dv));
            if (((nu === u) && (nv === v))) {
                break;
            }
            surface(h, nu, nv, 0, p);
            let err = distance(p, 0, q, 0);
            if ((Number.isFinite(err) && ((err - best) <= (eps * best)))) {
                best = err;
                u = nu;
                v = nv;
                moved = true;
                break;
            }
            du = (du * 0.5);
            dv = (dv * 0.5);
        }
        if (!(moved)) {
            break;
        }
    }
    out[0] = u;
    out[1] = v;
    surface(h, u, v, 0, p);
    for (let i = 0; i < 3; i++) {
        out[(2 + i)] = p[i];
    }
    out[5] = best;
}

function in_region(i, group) {
    let u = Math.trunc(i / 5);
    let v = (i % 5);
    if ((group === 1)) {
        return ((u > 0) && (u < 4) && (v > 0) && (v < 4));
    }
    if ((group === 2)) {
        return (u === 0);
    }
    if ((group === 3)) {
        return (u === 4);
    }
    if ((group === 4)) {
        return (v === 0);
    }
    return (v === 4);
}

function refine(h, q, i, d, out, scratch) {
    project_local(h, q, i, d, scratch);
    if ((scratch[5] < out[5])) {
        for (let j = 0; j < 6; j++) {
            out[j] = scratch[j];
        }
    }
}

function project(h, q, out) {
    let distances = new Float64Array(25);
    let seen = new Float64Array(25);
    let p = new Float64Array(3);
    let scratch = new Float64Array(6);
    let scale = 1e+100;
    for (let i = 0; i < 25; i++) {
        let u = (Math.trunc(i / 5) / 4.0);
        let v = ((i % 5) / 4.0);
        surface(h, u, v, 0, p);
        let d = distance(p, 0, q, 0);
        distances[i] = d;
        if ((d < scale)) {
            scale = d;
        }
    }
    out[5] = 1e+100;
    for (let group = 1; group < 6; group++) {
        let chosen = -(1);
        let lowest = 1e+100;
        for (let i = 0; i < 25; i++) {
            if ((in_region(i, group) && (distances[i] < lowest))) {
                lowest = distances[i];
                chosen = i;
            }
        }
        if (((chosen >= 0) && (seen[chosen] === 0.0))) {
            seen[chosen] = 1.0;
            refine(h, q, chosen, lowest, out, scratch);
        }
    }
    for (let i = 0; i < 25; i++) {
        if (((seen[i] === 0.0) && ((distances[i] - scale) <= (8.881784197001252e-16 * scale)))) {
            refine(h, q, i, distances[i], out, scratch);
        }
    }
}

function slot(row, col) {
    return ((7 * row) + ((col - row) + 3));
}

function interpolate(points, knots, out) {
    let sites = new Float64Array(N);
    let a = new Float64Array((7 * N));
    let rhs = new Float64Array((3 * N));
    let v = new Float64Array(4);
    for (let i = 1; i < N; i++) {
        sites[i] = (sites[(i - 1)] + distance(points, (3 * i), points, (3 * (i - 1))));
    }
    let total = sites[(N - 1)];
    for (let i = 1; i < N; i++) {
        sites[i] = (sites[i] / total);
    }
    for (let i = 0; i < (N + 4); i++) {
        knots[i] = ((i < 4) ? 0.0 : ((i >= N) ? 1.0 : (((sites[(i - 3)] + sites[(i - 2)]) + sites[(i - 1)]) / 3.0)));
    }
    for (let i = 0; i < N; i++) {
        let first = basis(knots, N, sites[i], 0, v);
        if (!((((i - 3) <= first) && (first <= i)))) { throw new Error("benchmark invariant"); }
        for (let j = 0; j < 4; j++) {
            a[slot(i, (first + j))] = v[j];
        }
        for (let c = 0; c < 3; c++) {
            rhs[((3 * i) + c)] = points[((3 * i) + c)];
        }
    }
    for (let k = 0; k < N; k++) {
        let pivot = a[slot(k, k)];
        if (!((Number.isFinite(pivot) && (pivot !== 0.0)))) { throw new Error("benchmark invariant"); }
        for (let i = (k + 1); i < Math.min(N, (k + 4)); i++) {
            let m = (a[slot(i, k)] / pivot);
            for (let j = (k + 1); j < Math.min(N, (k + 4)); j++) {
                a[slot(i, j)] = (a[slot(i, j)] - (m * a[slot(k, j)]));
            }
            for (let c = 0; c < 3; c++) {
                rhs[((3 * i) + c)] = (rhs[((3 * i) + c)] - (m * rhs[((3 * k) + c)]));
            }
        }
    }
    for (let k = (N - 1); k > -(1); k--) {
        for (let c = 0; c < 3; c++) {
            rhs[((3 * k) + c)] = (rhs[((3 * k) + c)] / a[slot(k, k)]);
        }
        for (let i = (k - 1); i > Math.max(-(1), (k - 4)); i--) {
            for (let c = 0; c < 3; c++) {
                rhs[((3 * i) + c)] = (rhs[((3 * i) + c)] - (a[slot(i, k)] * rhs[((3 * k) + c)]));
            }
        }
        for (let c = 0; c < 3; c++) {
            out[((4 * k) + c)] = rhs[((3 * k) + c)];
        }
        out[((4 * k) + 3)] = 1.0;
    }
}

function quant(h, x) {
    if (!((Number.isFinite(x) && (x > -(1000.0)) && (x < 1000.0)))) { throw new Error("benchmark invariant"); }
    return ((((65599 * h) + Math.floor((0.5 + (100000.0 * x)))) & MASK) >>> 0);
}

function digest(h, v, lo, hi) {
    let total = h;
    for (let i = lo; i < hi; i++) {
        total = quant(total, v[i]);
    }
    return total;
}

function eval_grid(patch) {
    let total = SEED;
    let p = new Float64Array(3);
    let d = new Float64Array(18);
    let f = new Float64Array(11);
    for (let i = 0; i < 128; i++) {
        for (let j = 0; j < 128; j++) {
            let u = (i / 127.0);
            let v = (j / 127.0);
            surface(patch, u, v, 0, p);
            surface(patch, u, v, 2, d);
            forms(d, f);
            total = digest(digest(digest(total, p, 0, 3), f, 0, 3), f, 9, 11);
        }
    }
    return total;
}

function interpolate_grid(points) {
    let total = SEED;
    let knots = new Float64Array((N + 4));
    let h = new Float64Array((4 * N));
    let b = new Float64Array(4);
    let d = new Float64Array(3);
    interpolate(points, knots, h);
    for (let i = 0; i < EVALS; i++) {
        let j = (4 * basis(knots, N, (i / 16383.0), 0, b));
        let w = contract(b, h, 0, (j + 3), 4);
        for (let c = 0; c < 3; c++) {
            d[c] = (contract(b, h, 0, (j + c), 4) / w);
        }
        total = digest(total, d, 0, 3);
    }
    return total;
}

function project_grid(h) {
    let total = SEED;
    let q = new Float64Array(3);
    let d = new Float64Array(6);
    for (let i = 0; i < 1000; i++) {
        q[0] = (0.15 + (0.7 * ((i % 997) / 997.0)));
        q[1] = (0.15 + (0.7 * (((i * 67) % 991) / 991.0)));
        q[2] = 0.55;
        project(h, q, d);
        total = digest(total, d, 0, 6);
    }
    return total;
}

function control_net() {
    let patch = new Float64Array(64);
    for (let i = 0; i < 16; i++) {
        let x = (Math.trunc(i / 4) / 3.0);
        let y = ((i % 4) / 3.0);
        let z = (0.2 * ((x * x) + (y * y)));
        let w = (1.0 + (0.05 * (i % 5)));
        patch[(4 * i)] = (w * x);
        patch[((4 * i) + 1)] = (w * y);
        patch[((4 * i) + 2)] = (w * z);
        patch[((4 * i) + 3)] = w;
    }
    return patch;
}

function interpolation_input() {
    let points = new Float64Array((3 * N));
    for (let i = 0; i < N; i++) {
        let x = (i / 4095.0);
        let y = (x * x);
        points[(3 * i)] = x;
        points[((3 * i) + 1)] = y;
        points[((3 * i) + 2)] = (x * y);
    }
    return points;
}

// V8 warms every code path in the same process before taking its timed sample.
const patch = control_net(), points = interpolation_input();
for (let i = 0; i < 5; i++) {
    eval_grid(patch); interpolate_grid(points); project_grid(patch);
}
const now = () => process.hrtime.bigint();
const t0 = now(), a = eval_grid(patch), t1 = now();
const b = interpolate_grid(points), t2 = now(), c = project_grid(patch), t3 = now();
console.log(`${t1-t0} ${t2-t1} ${t3-t2} ${a} ${b} ${c}`);
