// Matched binary64 kernels: Householder/Francis, complex elimination and Smallwood.
"use strict";
const {readFileSync} = require("node:fs");
const { performance } = require("node:perf_hooks");
const {sqrt, exp, sin, cos, abs: absf, min: minf, max: maxf} = Math;
const mini = minf, maxi = maxf;

function bad_pivot() { throw Error("unresolved complex pivot"); }

function hessenberg(h, n) {
    let v = new Float64Array(n);
    for (let k = 0; k < (n - 2); ++k) {
        let k1 = (k + 1);
        let sc = 0.0;
        for (let i = k1; i < n; ++i) {
            sc = maxf(sc, absf(h[((i * n) + k)]));
        }
        if ((sc === 0.0)) {
            continue;
        }
        let acc = 0.0;
        for (let i = k1; i < n; ++i) {
            v[i] = (h[((i * n) + k)] / sc);
            acc = (acc + (v[i] * v[i]));
        }
        let norm = sqrt(acc);
        let x0 = v[k1];
        let v0 = (x0 - ((x0 < 0.0) ? norm : -(norm)));
        let iv = (1.0 / sqrt(((v0 * v0) + maxf(0.0, ((norm * norm) - (x0 * x0))))));
        v[k1] = v0;
        for (let i = k1; i < n; ++i) {
            v[i] = (v[i] * iv);
        }
        for (let j = k; j < n; ++j) {
            let s = 0.0;
            for (let i = k1; i < n; ++i) {
                s = (s + (v[i] * h[((i * n) + j)]));
            }
            s = (2.0 * s);
            for (let i = k1; i < n; ++i) {
                h[((i * n) + j)] = (h[((i * n) + j)] - (s * v[i]));
            }
        }
        for (let i = 0; i < n; ++i) {
            let s = 0.0;
            for (let j = k1; j < n; ++j) {
                s = (s + (h[((i * n) + j)] * v[j]));
            }
            s = (2.0 * s);
            for (let j = k1; j < n; ++j) {
                h[((i * n) + j)] = (h[((i * n) + j)] - (s * v[j]));
            }
        }
    }
}

function chase(h, n, lo, hi, x0, y0, z0) {
    let x = x0;
    let y = y0;
    let z = z0;
    for (let k = (lo - 1); k < (hi - 1); ++k) {
        let r = (k + 1);
        let two = ((k + 3) > hi);
        if (two) {
            z = 0.0;
        }
        let sc = maxf(absf(x), maxf(absf(y), absf(z)));
        if ((sc > 0.0)) {
            let a = (x / sc);
            let b = (y / sc);
            let c = (z / sc);
            let norm = sqrt(((a * a) + ((b * b) + (c * c))));
            a = (a - ((a < 0.0) ? norm : -(norm)));
            let iv = (1.0 / sqrt(((a * a) + ((b * b) + (c * c)))));
            a = (a * iv);
            b = (b * iv);
            c = (c * iv);
            for (let j = maxi(lo, k); j < (hi + 1); ++j) {
                let p = ((r * n) + j);
                let third = (two ? 0.0 : h[(p + (2 * n))]);
                let s = (2.0 * ((a * h[p]) + ((b * h[(p + n)]) + (c * third))));
                h[p] = (h[p] - (s * a));
                h[(p + n)] = (h[(p + n)] - (s * b));
                if (!(two)) {
                    h[(p + (2 * n))] = (third - (s * c));
                }
            }
            for (let i = lo; i < (mini((k + 4), hi) + 1); ++i) {
                let p = ((i * n) + r);
                let third = (two ? 0.0 : h[(p + 2)]);
                let s = (2.0 * ((a * h[p]) + ((b * h[(p + 1)]) + (c * third))));
                h[p] = (h[p] - (s * a));
                h[(p + 1)] = (h[(p + 1)] - (s * b));
                if (!(two)) {
                    h[(p + 2)] = (third - (s * c));
                }
            }
            if ((k >= lo)) {
                h[(((r + 1) * n) + k)] = 0.0;
                if (!(two)) {
                    h[(((r + 2) * n) + k)] = 0.0;
                }
            }
        }
        if (((k + 1) < (hi - 1))) {
            x = h[(((r + 1) * n) + r)];
            y = h[(((r + 2) * n) + r)];
            z = (((r + 3) <= hi) ? h[(((r + 3) * n) + r)] : 0.0);
        }
    }
}

function roots(h, im, n) {
    hessenberg(h, n);
    let hi = (n - 1);
    let itr = 0;
    let steps = 0;
    let count = 0;
    while ((hi >= 0)) {
        let lo = hi;
        while ((lo > 0)) {
            let sub = absf(h[(((lo * n) + lo) - 1)]);
            if ((sub <= 1e-290)) {
                break;
            }
            let a = h[((((lo - 1) * n) + lo) - 1)];
            let b = h[((lo * n) + lo)];
            let sup = absf(h[(((lo - 1) * n) + lo)]);
            let sc = (absf(a) + absf(b));
            if ((sc === 0.0)) {
                let prev = ((lo > 1) ? absf(h[((((lo - 1) * n) + lo) - 2)]) : 0.0);
                let nxt = ((lo < hi) ? absf(h[(((lo + 1) * n) + lo)]) : 0.0);
                sc = (prev + nxt);
                if ((sc === 0.0)) {
                    sc = sup;
                }
            }
            if (((sc > 0.0) && (sub <= (2.220446049250313e-16 * sc)))) {
                let ab = maxf(sub, sup);
                let ba = minf(sub, sup);
                let aa = maxf(absf(b), absf((a - b)));
                let bb = minf(absf(b), absf((a - b)));
                let s = (aa + ab);
                if (((itr >= 20) || (s === 0.0) || ((ba * (ab / s)) <= maxf(1e-290, (2.220446049250313e-16 * (bb * (aa / s))))))) {
                    break;
                }
            }
            lo = (lo - 1);
        }
        if ((lo === hi)) {
            hi = (hi - 1);
            itr = 0;
            continue;
        }
        let m = (hi - 1);
        let a = h[((m * n) + m)];
        let b = h[((m * n) + hi)];
        let c = h[((hi * n) + m)];
        let d = h[((hi * n) + hi)];
        if ((lo === m)) {
            let sc = maxf(maxf(absf(a), absf(b)), maxf(absf(c), absf(d)));
            if ((sc > 0.0)) {
                let hd = ((0.5 * (a - d)) / sc);
                let disc = ((hd * hd) + ((b / sc) * (c / sc)));
                if ((disc < 0.0)) {
                    im[count] = (sc * sqrt(-(disc)));
                    count = (count + 1);
                }
            }
            hi = (hi - 2);
            itr = 0;
            continue;
        }
        let tr = (a + d);
        let det = ((a * d) - (b * c));
        if (((itr > 0) && ((itr % 10) === 0))) {
            let ex = (absf(c) + absf(h[((m * n) + (m - 1))]));
            let p = (d + ((((itr % 20) === 0) ? -(0.75) : 0.75) * ex));
            tr = (2.0 * p);
            det = ((p * p) + (0.4375 * (ex * ex)));
        }
        let h0 = h[((lo * n) + lo)];
        let h1 = h[(((lo + 1) * n) + lo)];
        chase(h, n, lo, hi, (((h0 * (h0 - tr)) + det) + (h[(((lo * n) + lo) + 1)] * h1)), (h1 * ((h0 + h[((((lo + 1) * n) + lo) + 1)]) - tr)), (h1 * h[((((lo + 2) * n) + lo) + 1)]));
        itr = (itr + 1);
        steps = (steps + 1);
        if ((steps >= (40 * n))) {
            return -(1);
        }
    }
    return count;
}

function companion(fx, h, n, w) {
    let nn = (n * n);
    let sx = (2 * n);
    let dm = 0.0;
    let km = 0.0;
    for (let i = 0; i < nn; ++i) {
        dm = maxf(dm, absf((fx[((4 * nn) + i)] + (w * fx[((6 * nn) + i)]))));
        km = maxf(km, absf(fx[((5 * nn) + i)]));
    }
    let s = maxf(dm, sqrt(km));
    for (let i = 0; i < (sx * sx); ++i) {
        h[i] = 0.0;
    }
    for (let i = 0; i < n; ++i) {
        h[(((i * sx) + n) + i)] = 1.0;
        for (let j = 0; j < n; ++j) {
            let p = ((i * n) + j);
            let q = (((i + n) * sx) + j);
            h[q] = ((-(fx[((5 * nn) + p)]) / s) / s);
            h[(q + n)] = (-((fx[((4 * nn) + p)] + (w * fx[((6 * nn) + p)]))) / s);
        }
    }
    return s;
}

function response(fx, x, a, n, w) {
    let nn = (n * n);
    let st = (2 * (n + 1));
    let ww = (w * w);
    for (let i = 0; i < n; ++i) {
        for (let j = 0; j < n; ++j) {
            let p = ((i * n) + j);
            let q = ((i * st) + (2 * j));
            a[q] = (fx[((2 * nn) + p)] - (ww * fx[p]));
            a[(q + 1)] = (w * (fx[(nn + p)] + (w * fx[((3 * nn) + p)])));
        }
        a[((i * st) + (2 * n))] = ((i === 8) ? (0.0001 * ww) : 0.0);
        a[(((i * st) + (2 * n)) + 1)] = ((i === 9) ? (-(0.0001) * ww) : 0.0);
    }
    let scales = new Float64Array(n);
    for (let i = 0; i < n; ++i) {
        let row = 0.0;
        for (let j = 0; j < n; ++j) {
            let p = ((i * st) + (2 * j));
            row = maxf(row, maxf(absf(a[p]), absf(a[(p + 1)])));
        }
        scales[i] = row;
    }
    for (let k = 0; k < n; ++k) {
        let ip = k;
        let sc = 0.0;
        for (let i = k; i < n; ++i) {
            let p = ((i * st) + (2 * k));
            let size = maxf(absf(a[p]), absf(a[(p + 1)]));
            if (((size > sc) && (scales[i] > 0.0) && ((size / scales[i]) > 1e-13))) {
                ip = i;
                sc = size;
            }
        }
        if ((sc === 0.0)) {
            bad_pivot();
        }
        if ((ip !== k)) {
            let row = scales[k];
            scales[k] = scales[ip];
            scales[ip] = row;
            for (let j = 0; j < st; ++j) {
                let b = a[((k * st) + j)];
                a[((k * st) + j)] = a[((ip * st) + j)];
                a[((ip * st) + j)] = b;
            }
        }
        let q = ((k * st) + (2 * k));
        let u = (a[q] / sc);
        let v = (a[(q + 1)] / sc);
        let d = ((u * u) + (v * v));
        u = (u / d);
        v = (v / d);
        for (let i = (k + 1); i < n; ++i) {
            let p = ((i * st) + (2 * k));
            let ar = (a[p] / sc);
            let ai = (a[(p + 1)] / sc);
            let xr = ((ar * u) + (ai * v));
            let xi = ((ai * u) - (ar * v));
            for (let j = (k + 1); j < (n + 1); ++j) {
                p = ((i * st) + (2 * j));
                let t = ((k * st) + (2 * j));
                a[p] = (a[p] - ((xr * a[t]) - (xi * a[(t + 1)])));
                a[(p + 1)] = (a[(p + 1)] - ((xr * a[(t + 1)]) + (xi * a[t])));
            }
        }
    }
    for (let k = 0; k < n; ++k) {
        let i = ((n - 1) - k);
        let rr = a[((i * st) + (2 * n))];
        let ii = a[(((i * st) + (2 * n)) + 1)];
        for (let j = (i + 1); j < n; ++j) {
            let p = ((i * st) + (2 * j));
            rr = (rr - ((a[p] * x[(2 * j)]) - (a[(p + 1)] * x[((2 * j) + 1)])));
            ii = (ii - ((a[p] * x[((2 * j) + 1)]) + (a[(p + 1)] * x[(2 * j)])));
        }
        let p = ((i * st) + (2 * i));
        let sc = maxf(absf(a[p]), absf(a[(p + 1)]));
        let u = (a[p] / sc);
        let v = (a[(p + 1)] / sc);
        let d = ((u * u) + (v * v));
        let r0 = (rr / sc);
        let i0 = (ii / sc);
        x[(2 * i)] = (((r0 * u) + (i0 * v)) / d);
        x[((2 * i) + 1)] = (((i0 * u) - (r0 * v)) / d);
    }
}

function shock(samples, out, n, hz) {
    let x0 = (6.283185307179586 * (0.00048828125 * hz));
    let a = (x0 * 0.05);
    let b = (x0 * sqrt(((1.0 - 0.05) * (1.0 + 0.05))));
    let e = exp(-(a));
    let l = (1.0 - e);
    let si = (sin(b) / b);
    let om = (1.0 - si);
    let sc = (si - cos(b));
    let h = sin((0.5 * b));
    let dc = ((l * l) + ((4.0 * e) * (h * h)));
    let b0 = (l + (e * om));
    let b1 = ((2.0 * e) * sc);
    let b2 = (e * (om - l));
    let a1 = 0.0;
    let a2 = 0.0;
    let y = 0.0;
    let dy = 0.0;
    let pos = 0.0;
    let neg = 0.0;
    for (let i = 0; i < n; ++i) {
        let x = samples[i];
        let u = ((b0 * x) + ((b1 * a1) + (b2 * a2)));
        dy = ((((e * e) * dy) - (dc * y)) + u);
        y = (y + dy);
        pos = maxf(pos, y);
        neg = maxf(neg, -(y));
        a2 = a1;
        a1 = x;
    }
    out[0] = maxf(pos, neg);
    out[1] = pos;
    out[2] = neg;
}

const args = process.argv.slice(2);
if (args.length !== 2) throw Error("expected workload and fixture");
const fx = Float64Array.from(readFileSync(args[1], "utf8").trim().split(/\s+/), Number);
if (fx.length !== 4032) throw Error("fixture shape");
const samples = Float64Array.from({length: 4096}, (_, i) => (i % 257 - 128) / 128.0);
const a = new Float64Array(2304), x = new Float64Array(48);
function hash(h, n, scale) {
    for (let i = 0; i < n; ++i) {
        const q = x[i] * scale + 0.25;
        if (!Number.isFinite(q) || q < -2147483648 || q > 2147483647) throw Error("checksum lane");
        h = Math.imul(h ^ Math.trunc(q), 16777619) >>> 0;
    }
    return h;
}
function camp(i) {
    const s = companion(fx, a, 24, (60.0 + 60.0*i)*0.10471975511965977);
    if (roots(a, x, 48) !== 24) throw Error("nonoscillatory benchmark pole");
    for (let j = 0; j < 24; ++j) x[j] *= s;
    x.subarray(0, 24).sort();
}
const task = args[0];
for (let i = 0; i < 600; ++i) {
    if (task === "campbell") camp(i % 40);
    else if (task === "frf") response(fx, x, a, 24, 10.0 + 0.5*i);
    else if (task === "srs") shock(samples, x, 4096, 10.0 + 4.0*(i % 100));
    else throw Error("unknown workload");
}
let h = 2166136261;
const t = performance.now();
if (task === "campbell") {
    for (let i = 0; i < 40; ++i) { camp(i); h = hash(h, 24, 1000.0); }
} else if (task === "frf") {
    for (let i = 0; i < 2000; ++i) { response(fx, x, a, 24, 10.0 + 0.5*i); h = hash(h, 48, 100000.0); }
} else {
    for (let i = 0; i < 100; ++i) { shock(samples, x, 4096, 10.0 + 4.0*i); h = hash(h, 3, 1000000.0); }
}
console.log(`${(performance.now() - t).toFixed(9)} ${h}`);
