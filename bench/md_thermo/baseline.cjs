// Fixed-size scalar reference kernels, shared algorithm with baseline.py.
'use strict';
const fs = require('node:fs');
const {performance} = require('node:perf_hooks');
function b_require(x) { if (!x) throw new Error('benchmark fixture invariant failed'); }
function b_clamp(x, l, h) { return Math.max(l, Math.min(h,x)); }

function b_wrap(x) {
    if (((0.0 <= x) && (x < 11.0))) {
        return x;
    }
    let y = (x - (11.0 * Math.floor((x / 11.0))));
    if ((y < 0.0)) {
        let r = (y + 11.0);
        if ((r < 11.0)) {
            return r;
        }
        return 0.0;
    }
    if ((y >= 11.0)) {
        return 0.0;
    }
    return y;
}

function b_image(d) {
    if ((d > 5.5)) {
        return (d - 11.0);
    }
    if ((d < (-5.5))) {
        return (d + 11.0);
    }
    return d;
}

function b_center(q, o) {
    let x = Math.min(3, Math.trunc(((q[o] / 11.0) * 4.0)));
    let y = Math.min(3, Math.trunc(((q[(o + 1)] / 11.0) * 4.0)));
    let z = Math.min(3, Math.trunc(((q[(o + 2)] / 11.0) * 4.0)));
    return (x + (4 * (y + (4 * z))));
}

function b_neighbor(c, d) {
    if ((d == 0)) {
        return c;
    }
    if ((d == 1)) {
        return ((c + 1) & 3);
    }
    return ((c + 3) & 3);
}

function b_accum(out, i, x) {
    let y = (x - out[(i + 10)]);
    let old = out[i];
    let s = (old + y);
    out[i] = s;
    out[(i + 10)] = ((s - old) - y);
}

function b_pair(q, i, j, wc, fc, out) {
    let x = b_image((q[i] - q[j]));
    let y = b_image((q[(i + 1)] - q[(j + 1)]));
    let z = b_image((q[(i + 2)] - q[(j + 2)]));
    let d2 = (((x * x) + (y * y)) + (z * z));
    if ((d2 >= 6.25)) {
        return;
    }
    let rr = Math.sqrt(d2);
    let ir = (1.0 / rr);
    let p = (1.0 / d2);
    let s = ((p * p) * p);
    let d = ((24.0 * ir) * (s * ((2.0 * s) - 1.0)));
    let a = (ir * (d - fc));
    let fx = (a * x);
    let fy = (a * y);
    let fz = (a * z);
    out[i] += fx;
    out[(i + 1)] += fy;
    out[(i + 2)] += fz;
    out[j] -= fx;
    out[(j + 1)] -= fy;
    out[(j + 2)] -= fz;
    b_accum(out, 1500, ((((4.0 * s) * (s - 1.0)) - wc) + ((rr - 2.5) * fc)));
    b_accum(out, 1501, (x * fx));
    b_accum(out, 1502, (x * fy));
    b_accum(out, 1503, (x * fz));
    b_accum(out, 1504, (y * fx));
    b_accum(out, 1505, (y * fy));
    b_accum(out, 1506, (y * fz));
    b_accum(out, 1507, (z * fx));
    b_accum(out, 1508, (z * fy));
    b_accum(out, 1509, (z * fz));
}

function b_forces(q, w, links, out) {
    for (let i = 0; i < 1520; ++i) {
        out[i] = 0.0;
    }
    for (let i = 0; i < 64; ++i) {
        links[i] = (-1);
    }
    for (let i = 0; i < 1500; ++i) {
        w[i] = b_wrap(q[i]);
    }
    for (let i = 0; i < 500; ++i) {
        let a = (499 - i);
        let cell = b_center(w, (3 * a));
        links[(64 + a)] = links[cell];
        links[cell] = a;
    }
    let sc = ((0.16 * 0.16) * 0.16);
    let wc = ((4.0 * sc) * (sc - 1.0));
    let fc = ((24.0 * 0.4) * (sc * ((2.0 * sc) - 1.0)));
    for (let i = 0; i < 500; ++i) {
        let home = b_center(w, (3 * i));
        for (let dz = 0; dz < 3; ++dz) {
            let cz = b_neighbor(Math.floor(home / 16), dz);
            for (let dy = 0; dy < 3; ++dy) {
                let cy = b_neighbor((Math.floor(home / 4) & 3), dy);
                for (let dx = 0; dx < 3; ++dx) {
                    let cx = b_neighbor((home & 3), dx);
                    let j = links[(cx + (4 * (cy + (4 * cz))))];
                    while ((j >= 0)) {
                        if ((i < j)) {
                            b_pair(w, (3 * i), (3 * j), wc, fc, out);
                        }
                        j = links[(64 + j)];
                    }
                }
            }
        }
    }
}

function b_next_seed(seed) {
    return ((48271 * seed) % 2147483647);
}

function b_kinetic(v) {
    let k = 0.0;
    for (let i = 0; i < 500; ++i) {
        let o = (3 * i);
        k += (((v[o] * v[o]) + (v[(o + 1)] * v[(o + 1)])) + (v[(o + 2)] * v[(o + 2)]));
    }
    return (0.5 * k);
}

function b_trajectory(q0, v0, steps, stochastic, out) {
    let q = new Float64Array(1500);
    let v = new Float64Array(1500);
    let w = new Float64Array(1500);
    let f = new Float64Array(1520);
    let links = new Int32Array(564);
    for (let i = 0; i < 1500; ++i) {
        q[i] = q0[i];
        v[i] = v0[i];
    }
    let seed = 16271;
    let dt = 0.002;
    let h = 0.001;
    let decay = Math.exp(((-0.8) * dt));
    let sd = Math.sqrt((0.7 * (1.0 - Math.exp(((-1.6) * dt)))));
    b_forces(q, w, links, f);
    let e0 = (b_kinetic(v) + f[1500]);
    let drift = 0.0;
    let km = 0.0;
    let um = 0.0;
    for (let step = 0; step < steps; ++step) {
        for (let i = 0; i < 1500; ++i) {
            v[i] += (h * f[i]);
        }
        if (stochastic) {
            for (let i = 0; i < 1500; ++i) {
                q[i] += (h * v[i]);
            }
            for (let i = 0; i < 750; ++i) {
                seed = b_next_seed(seed);
                let rr = Math.sqrt(((-2.0) * Math.log((seed * 4.656612875245797e-10))));
                seed = b_next_seed(seed);
                let a = (seed * 2.9258361598967697e-09);
                v[(2 * i)] = ((decay * v[(2 * i)]) + (sd * (rr * Math.cos(a))));
                v[((2 * i) + 1)] = ((decay * v[((2 * i) + 1)]) + (sd * (rr * Math.sin(a))));
            }
            for (let i = 0; i < 1500; ++i) {
                q[i] += (h * v[i]);
            }
        } else {
            for (let i = 0; i < 1500; ++i) {
                q[i] += (dt * v[i]);
            }
        }
        b_forces(q, w, links, f);
        for (let i = 0; i < 1500; ++i) {
            v[i] += (h * f[i]);
        }
        let ke = b_kinetic(v);
        let u = f[1500];
        drift = Math.max(drift, Math.abs(((ke + u) - e0)));
        km += ((ke - km) / (step + 1));
        um += ((u - um) / (step + 1));
    }
    out[4510] = e0;
    out[4511] = drift;
    out[4512] = km;
    out[4513] = um;
    for (let i = 0; i < 1500; ++i) {
        out[i] = q[i];
        out[(1500 + i)] = v[i];
    }
    for (let i = 0; i < 1510; ++i) {
        out[(3000 + i)] = f[i];
    }
}

function b_row(dot, x, o) {
    let r = 0.0;
    for (let j = 0; j < 6; ++j) {
        r += (dot[(o + j)] * x[j]);
    }
    return r;
}

function b_polynomial(z, b, c, d) {
    return ((z * ((z * (z + b)) + c)) + d);
}

function b_polish(z0, b, c, d) {
    let z = z0;
    for (let i = 0; i < 3; ++i) {
        let der = ((z * ((3.0 * z) + (2.0 * b))) + c);
        if ((der != 0.0)) {
            let step = (b_polynomial(z, b, c, d) / der);
            if ((Math.abs(step) < (1e-08 + (0.25 * Math.abs(z))))) {
                z -= step;
            }
        }
    }
    return z;
}

function b_cbrt(x) {
    if ((x == 0.0)) {
        return 0.0;
    }
    let a = Math.abs(x);
    let y = Math.exp((Math.log(a) / 3.0));
    let u = (((2.0 * y) + (a / (y * y))) / 3.0);
    if ((x < 0.0)) {
        return (-u);
    }
    return u;
}

function b_attraction(a, b, z) {
    let den = (z - (0.41421356237309503 * b));
    let x = ((2.82842712474619 * b) / den);
    if ((x < 1e-08)) {
        return ((a / den) * (1.0 - (0.5 * x)));
    }
    return ((a / den) * (Math.log1p(x) / x));
}

function b_gibbs(a, b, z) {
    return (((z - 1.0) - Math.log((z - b))) - b_attraction(a, b, z));
}

function b_eos_root(a, b, phase) {
    let c2 = ((2.0 * b) - (1.0 + b));
    let c1 = (a + ((-(b * b)) - ((2.0 * b) * (1.0 + b))));
    let c0 = (-(((-(b * b)) * (1.0 + b)) + (a * b)));
    let t = (c2 / 3.0);
    let p = ((c1 - (c2 * t)) / 3.0);
    let q = ((-0.5) * (c0 + (t * ((2.0 * (t * t)) - c1))));
    let disc = ((q * q) + (p * (p * p)));
    if (((p < 0.0) && (disc <= 0.0))) {
        let rad = (2.0 * Math.sqrt((-p)));
        let t0 = (Math.atan2(Math.sqrt(Math.max(0.0, (-disc))), q) / 3.0);
        let z0 = b_polish(((rad * Math.cos((t0 + 2.0943951023931957))) - t), c2, c1, c0);
        let z1 = b_polish(((rad * Math.cos((t0 - 2.0943951023931957))) - t), c2, c1, c0);
        let z2 = b_polish(((rad * Math.cos(t0)) - t), c2, c1, c0);
        let l = z0;
        if ((l <= b)) {
            l = z1;
        }
        if ((l <= b)) {
            l = z2;
        }
        if ((phase < 0)) {
            return l;
        }
        if (((phase == 0) && (b_gibbs(a, b, l) < b_gibbs(a, b, z2)))) {
            return l;
        }
        return z2;
    }
    let s = Math.sqrt(Math.max(0.0, disc));
    if ((q < 0.0)) {
        s = (-s);
    }
    let u = b_cbrt((q + s));
    let v = 0.0;
    if ((u != 0.0)) {
        v = ((-p) / u);
    }
    return b_polish(((u + v) - t), c2, c1, c0);
}

function b_phase_state(aa, bb, dd, rt, x, phase, phi) {
    let ab = new Float64Array(6);
    let a = 0.0;
    let b = 0.0;
    let d = 0.0;
    for (let i = 0; i < 6; ++i) {
        ab[i] = b_row(aa, x, (6 * i));
        a += (x[i] * ab[i]);
        b += (x[i] * bb[i]);
        d += (x[i] * b_row(dd, x, (6 * i)));
    }
    let z = b_eos_root(a, b, phase);
    b_require((z > b));
    let lg = Math.log((z - b));
    let l = b_attraction(a, b, z);
    for (let i = 0; i < 6; ++i) {
        let bi = (bb[i] / b);
        phi[i] = (((bi * (z - 1.0)) - lg) - (l * ((2.0 * (ab[i] / a)) - bi)));
    }
    let dl = ((d / a) * l);
    phi[6] = (rt * (((z - 1.0) - l) + dl));
    phi[7] = (8.31446261815324 * (lg + dl));
    return z;
}

function b_weights(z, w, f, sign, out) {
    let s = 0.0;
    for (let i = 0; i < 6; ++i) {
        out[i] = (z[i] * Math.exp(b_clamp((sign * (w[i] - f[i])), (-500.0), 500.0)));
        s += out[i];
    }
    for (let i = 0; i < 6; ++i) {
        out[i] /= s;
    }
}

function b_tangent_gap(z, trial, lf, phi) {
    let tpd = 0.0;
    for (let i = 0; i < 6; ++i) {
        tpd += (trial[i] * ((Math.log(trial[i]) - Math.log(z[i])) + (phi[i] - lf[i])));
    }
    return tpd;
}

function b_unstable(aa, bb, dd, rt, z, lf, wilson, phase) {
    let old = new Float64Array(6);
    let next = new Float64Array(6);
    let phi = new Float64Array(8);
    let zero = new Float64Array(6);
    b_weights(z, wilson, zero, phase, old);
    for (let k = 0; k < 140; ++k) {
        b_phase_state(aa, bb, dd, rt, old, 0, phi);
        if ((b_tangent_gap(z, old, lf, phi) < (-1e-10))) {
            return true;
        }
        b_weights(z, lf, phi, 1.0, next);
        let d = 0.0;
        let dz = 0.0;
        for (let i = 0; i < 6; ++i) {
            d = Math.max(d, Math.abs((old[i] - next[i])));
            dz = Math.max(dz, Math.abs((z[i] - next[i])));
            old[i] = next[i];
        }
        if (((d < 1e-09) || (dz < 1e-09))) {
            return false;
        }
    }
    b_require(false);
    return false;
}

function b_rr(z, k, b) {
    let f = 0.0;
    for (let i = 0; i < 6; ++i) {
        f += (z[i] * ((k[i] - 1.0) / ((1.0 - b) + (b * k[i]))));
    }
    return f;
}

function b_rr_beta(z, k) {
    let l = 0.0;
    let h = 1.0;
    let b = 0.5;
    for (let step = 0; step < 80; ++step) {
        let f = 0.0;
        let d = 0.0;
        for (let i = 0; i < 6; ++i) {
            let r = ((k[i] - 1.0) / ((1.0 - b) + (b * k[i])));
            let v = (z[i] * r);
            f += v;
            d -= (v * r);
        }
        if ((Math.abs(f) < 1e-16)) {
            return b;
        }
        if ((f > 0.0)) {
            l = b;
        }
        if ((f < 0.0)) {
            h = b;
        }
        let mid = (0.5 * (l + h));
        if (((mid == l) || (mid == h))) {
            return mid;
        }
        let v0 = (b - (f / d));
        b = mid;
        if (((v0 > l) && (v0 < h))) {
            b = v0;
        }
    }
    return b;
}

function b_flash(c, z, temp, pres, o, out) {
    let a = new Float64Array(6);
    let bb = new Float64Array(6);
    let aa = new Float64Array(36);
    let dd = new Float64Array(36);
    let slope = new Float64Array(6);
    let rt = (8.31446261815324 * temp);
    let w = new Float64Array(6);
    let k = new Float64Array(6);
    let x = new Float64Array(6);
    let y = new Float64Array(6);
    let l = new Float64Array(8);
    let v = new Float64Array(8);
    for (let i = 0; i < 6; ++i) {
        let tr = (temp / c[(3 * i)]);
        let pc = c[((3 * i) + 1)];
        let om = c[((3 * i) + 2)];
        let kap = (0.37464 + (om * (1.54226 - (0.26992 * om))));
        let s = (1.0 + (kap * (1.0 - Math.sqrt(tr))));
        let p = (pres / pc);
        let base = (Math.sqrt((0.4572355289213822 * p)) / tr);
        a[i] = (base * Math.abs(s));
        let sign = (-0.5);
        if ((s < 0.0)) {
            sign = 0.5;
        }
        slope[i] = (sign * (base * (kap * Math.sqrt(tr))));
        bb[i] = (0.07779607390388846 * (p / tr));
        w[i] = b_clamp(((Math.log(pc) - Math.log(pres)) + ((5.373 * (1.0 + om)) * (1.0 - (c[(3 * i)] / temp)))), (-40.0), 40.0);
    }
    for (let i = 0; i < 6; ++i) {
        for (let j = 0; j < 6; ++j) {
            aa[((6 * i) + j)] = (a[i] * a[j]);
            dd[((6 * i) + j)] = ((a[i] * slope[j]) + (a[j] * slope[i]));
        }
    }
    let lf = new Float64Array(8);
    b_phase_state(aa, bb, dd, rt, z, 0, lf);
    let uv = b_unstable(aa, bb, dd, rt, z, lf, w, 1);
    if ((!uv)) {
        uv = b_unstable(aa, bb, dd, rt, z, lf, w, (-1));
    }
    b_require(uv);
    for (let t = 0; t < 140; ++t) {
        for (let i = 0; i < 6; ++i) {
            k[i] = Math.exp(b_clamp(w[i], (-60.0), 60.0));
        }
        b_require(((b_rr(z, k, 0.0) > 0.0) && (b_rr(z, k, 1.0) < 0.0)));
        let beta = b_rr_beta(z, k);
        for (let i = 0; i < 6; ++i) {
            x[i] = (z[i] / ((1.0 - beta) + (beta * k[i])));
            y[i] = (k[i] * x[i]);
        }
        let lz = b_phase_state(aa, bb, dd, rt, x, 0, l);
        let vz = b_phase_state(aa, bb, dd, rt, y, 0, v);
        let err = 0.0;
        let sep = 0.0;
        for (let i = 0; i < 6; ++i) {
            let eq = (l[i] - v[i]);
            err = Math.max(err, Math.abs((w[i] - eq)));
            sep = Math.max(sep, Math.abs((x[i] - y[i])));
            w[i] = eq;
        }
        b_require((sep >= 1e-08));
        if ((err < 2e-12)) {
            let dg = (((1.0 - beta) * b_tangent_gap(z, x, lf, l)) + (beta * b_tangent_gap(z, y, lf, v)));
            b_require(((dg < 0.0) && (lz <= vz)));
            out[o] = beta;
            out[(o + 1)] = lz;
            out[(o + 2)] = vz;
            for (let i = 0; i < 6; ++i) {
                out[((o + 3) + i)] = x[i];
                out[((o + 9) + i)] = y[i];
            }
            out[(o + 15)] = l[6];
            out[(o + 16)] = l[7];
            out[(o + 17)] = v[6];
            out[(o + 18)] = v[7];
            return;
        }
    }
    b_require(false);
}

function b_flash_batch(c, z, n, out) {
    for (let i = 0; i < n; ++i) {
        let temp = (276.0 + ((i % 32) * 0.25));
        let press = (1590000.0 + ((Math.floor(i / 32) % 64) * 5000.0));
        b_flash(c, z, temp, press, (19 * i), out);
    }
}

function b_digest(a, n, scale) {
    let h = 2166136261;
    for (let i = 0; i < n; ++i) {
        let q = Math.trunc((a[i] * scale));
        h = Math.imul(h ^ (q | 0), 16777619) >>> 0;
    }
    return h;
}

const raw = fs.readFileSync(process.argv[2]);
b_require(raw.length === 3024 * 8);
const data = new Float64Array(3024);
for (let i = 0; i < data.length; ++i) {
    data[i] = raw.readDoubleLE(8 * i);
    b_require(Number.isFinite(data[i]));
}
const q = data.subarray(0,1500), v = data.subarray(1500,3000);
const c = data.subarray(3000,3018), z = data.subarray(3018);
const a = new Float64Array(4514), b = new Float64Array(4514), batch = new Float64Array(38000);
// At least 500 calls into the kernels before taking measurements. No BigInt.
for (let i=0; i<500; ++i) {
    b_trajectory(q,v,1,i % 2 !== 0,i % 2 !== 0 ? a : b);
    b_flash_batch(c,z,1,batch);
}
const t0=performance.now(); b_trajectory(q,v,100,false,a);
const t1=performance.now(); b_trajectory(q,v,80,true,b);
const t2=performance.now(); b_flash_batch(c,z,2000,batch);
const t3=performance.now();
console.log(Math.round((t1-t0)*1e6),Math.round((t2-t1)*1e6),Math.round((t3-t2)*1e6),
    b_digest(a,4514,1e5),b_digest(b,4514,1e5),b_digest(batch,38000,1e6));
