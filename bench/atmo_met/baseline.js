// Scalar binary64 atmospheric comparison arm. See baseline.py for the common algorithm.
'use strict';
const { performance } = require('node:perf_hooks');

const E = new Float64Array([2.6264836340240917e-11, 1.8232522867668653e-08, 3.0290772846152594e-06, 0.0001835837919508657, 0.005316161392268461, 0.0881144041618458, 0.9423699642551805, 6.965760091147332, 37.666998017875926, 159.95360331809957, 561.9822563330814, 1689.4688985265, 4458.44710914939, 10545.480905921286]);
const K = new Float64Array([-1.004399951265423, -0.5554980596814857, -0.28801300488756165, -0.13430897486099905, -0.05376054445420236, -0.02089051273796311, -0.019170950383433413, -0.03758806693420663, -0.06864517791747653, -0.10715447892169788, -0.149481027111531, -0.19305588246110725, -0.23605471404782422, -0.2771810191012113]);

function sat(temp) {
    let i = (Math.trunc((temp * 0.0625)) - 7);
    let base = (112 + (16 * i));
    let d = (temp - base);
    let v = (d / (base * temp));
    let z = ((d / base) / (2.0 + (d / base)));
    let z2 = (z * z);
    let l = ((2.0 * z) * (1.0 + (z2 * (0.3333333333333333 + (z2 * (0.2 + (z2 * (0.14285714285714285 + (z2 * (0.1111111111111111 + (z2 * (0.09090909090909091 + (z2 / 13)))))))))))));
    let h0 = Math.tanh((0.0415 * (base - 218.8)));
    let hd = Math.tanh((0.0415 * d));
    let dh = ((hd * ((1.0 - h0) * (1.0 + h0))) / (1.0 + (h0 * hd)));
    let h = (h0 + dh);
    let db = (((1331.22 * v) - (9.44523 * l)) + (0.014025 * d));
    let da = (((6763.22 * v) - (4.21 * l)) + (0.000367 * d));
    let inv = (1.0 / temp);
    let inv2 = (inv * inv);
    let ap = (((6763.22 * inv2) - (4.21 * inv)) + 0.000367);
    let bp = (((1331.22 * inv2) - (9.44523 * inv)) + 0.014025);
    let hp = (0.0415 * ((1.0 - h) * (1.0 + h)));
    let e = ((temp == 273.16) ? 611.657 : (E[i] * Math.exp((da + ((dh * K[i]) + (h * db))))));
    return [e, (e * (ap + ((h * bp) + (hp * (K[i] + db)))))];
}

function press(t0) {
    let [e, ] = sat(t0);
    return e;
}

function ratio(p, e) {
    return (0.621945 * (e / (p - e)));
}

function residual(x, kind, temp, p, e0, w) {
    let [e, de] = sat(x);
    if (kind == 0) {
        return [(e - e0), de];
    }
    if (kind == 1) {
        let ep = (e0 * Math.pow((x / temp), 3.497648493293851));
        return [(e - ep), (de - (ep * (3.497648493293851 / x)))];
    }
    let c = (1004.0 + (1860.0 * w));
    let latent = (2501000.0 - (2326.0 * (x - 273.15)));
    let gap = (p - e);
    let dw = (0.621945 * (((p / (p - e0)) * (e - e0)) / gap));
    let der = ((0.621945 / gap) * ((p / gap) * de));
    return [((x - temp) + (dw * (latent / c))), (1.0 + (((latent * der) - (2326.0 * dw)) / c))];
}

function root(kind, temp, p, e, w) {
    let lo = 123.0;
    let hi = temp;
    let [fl, ] = residual(lo, kind, temp, p, e, w);
    let [fh, ] = residual(hi, kind, temp, p, e, w);
    if (fl == 0.0) {
        return lo;
    }
    if (fh == 0.0) {
        return hi;
    }
    if (!((fl < 0.0) && (fh > 0.0))) throw new Error("invalid fixture");
    let x = (0.5 * (lo + hi));
    for (let i = 0; i < 81; ++i) {
        let [f, df] = residual(x, kind, temp, p, e, w);
        if (f == 0.0) {
            return x;
        }
        if (f < 0.0) {
            lo = x;
        } else {
            hi = x;
        }
        let mid = (lo + (0.5 * (hi - lo)));
        let y = (x - (f / df));
        if ((mid == lo) || (mid == hi) || (i == 80)) {
            ([fl, ] = residual(lo, kind, temp, p, e, w));
            ([fh, ] = residual(hi, kind, temp, p, e, w));
            return (((-fl) < fh) ? lo : hi);
        }
        x = (((lo < y) && (y < hi)) ? y : mid);
    }
    return x;
}

function psychro_cell(i) {
    let temp = (268.0 + (0.067 * (i % 811)));
    let p = (70000.0 + (137.0 * (i % 251)));
    let rh = (0.15 + (0.001 * (i % 850)));
    let es = press(temp);
    if (!((p > es) && (0.0 <= rh) && (rh <= 1.0))) throw new Error("invalid fixture");
    let e = (rh * es);
    let w = ratio(p, e);
    let tw = root(2, temp, p, e, w);
    let tl = root(1, temp, p, e, 0.0);
    let pl = (p * Math.pow((tl / temp), 3.497648493293851));
    let td = root(0, temp, p, e, 0.0);
    let bl = (56.0 + (1.0 / ((1.0 / (td - 56.0)) + (Math.log((temp / td)) / 800.0))));
    let th = (temp * Math.pow((100000.0 / (p - e)), 0.2854));
    let x = (((0.28 * w) * Math.log((temp / bl))) + ((((3036.0 / bl) - 1.78) * w) * (1.0 + (0.448 * w))));
    return (((0.001 * es) + tw) + ((0.001 * pl) + (tl + (th * Math.exp(x)))));
}

function logdepth(p, q) {
    let x = ((p - q) / q);
    let z = (1.0 + x);
    if (z == 1.0) {
        return x;
    }
    return ((x < 0.5) ? (Math.log(z) * (x / (z - 1.0))) : Math.log((p / q)));
}

function slope(temp, p) {
    let e = press(temp);
    if (!((0.0 < e) && (e < p))) throw new Error("invalid fixture");
    let wt = (0.621945 * (e / p));
    let dt = ((p - e) / p);
    return ((((287.05 * temp) * dt) + (2500000.0 * wt)) / ((1004.0 * dt) + ((13541739244.03414 / (temp * temp)) * wt)));
}

function rk4(x, p, pm, pe, h) {
    let half = (0.5 * h);
    let k1 = slope(x, p);
    let k2 = slope((x + (half * k1)), pm);
    let k3 = slope((x + (half * k2)), pm);
    let k4 = slope((x + (h * k3)), pe);
    return (x + ((h / 6.0) * ((k1 + k4) + (2.0 * (k2 + k3)))));
}

function advance(temp, p, q, h) {
    let h2 = (0.5 * h);
    let h4 = (0.25 * h);
    let e8 = Math.exp((0.125 * h));
    let p1 = (p * e8);
    let p2 = (p1 * e8);
    let p3 = (p2 * e8);
    let p4 = (p3 * e8);
    let p5 = (p4 * e8);
    let p6 = (p5 * e8);
    let p7 = (p6 * e8);
    let v1 = rk4(temp, p, p4, q, h);
    let v2 = rk4(rk4(temp, p, p2, p4, h2), p4, p6, q, h2);
    let v3 = rk4(rk4(rk4(rk4(temp, p, p1, p2, h4), p2, p3, p4, h4), p4, p5, p6, h4), p6, p7, q, h4);
    let a = ((v2 - v1) / 15.0);
    let b = ((v3 - v2) / 15.0);
    return (v3 + (((47.0 * b) - a) / 31.0));
}

function moist(temp, p, q) {
    let d = logdepth(p, q);
    let n = (1 + Math.trunc((64.0 * d)));
    let h = ((-d) / n);
    for (let i = 0; i < n; ++i) {
        let x = ((i == 0) ? p : (p * Math.exp((i * h))));
        let y = (((i + 1) == n) ? q : (p * Math.exp(((i + 1) * h))));
        temp = advance(temp, x, y, h);
    }
    return temp;
}

function virtual_temp(temp, p, e) {
    return (temp / (1.0 - (0.378055 * (e / p))));
}

function split(a, b) {
    let aa = Math.abs(a);
    let bb = Math.abs(b);
    if (aa > bb) {
        return (1.0 / (1.0 + (bb / aa)));
    }
    let u = (aa / bb);
    return (u / (1.0 + u));
}

function areas(a, b, d) {
    let half = (143.525 * d);
    let pa = (a > 0.0);
    let pb = (b > 0.0);
    if (pa == pb) {
        let v = ((half * a) + (half * b));
        if (pa) {
            return [v, 0.0];
        }
        return [0.0, v];
    }
    let x = split(a, b);
    let lo = (half * (x * a));
    let hi = (half * ((1.0 - x) * b));
    if (pa) {
        return [lo, hi];
    }
    return [hi, lo];
}

function sounding_cell(i) {
    let p0 = (100000.0 + (9.0 * (i % 71)));
    let src = (302.0 + (0.012 * (i % 73)));
    const p = new Float64Array(40);
    const ts = new Float64Array(40);
    const rh = new Float64Array(40);
    const tv = new Float64Array(40);
    const parcel = new Float64Array(40);
    for (let k = 0; k < 40; ++k) {
        p[k] = (p0 - (2300.0 * k));
        ts[k] = ((k < 3) ? (src + (0.3 * k)) : ((src - (2.78 * k)) + ((0.55 * ((k % 7) - 3)) + ((k >= 35) ? 13.0 : 0.0))));
        rh[k] = ((k == 0) ? 1.0 : (0.4 + (0.05 * (k % 6))));
        if (!((p[k] > press(ts[k])) && (0.0 <= rh[k]) && (rh[k] <= 1.0))) throw new Error("invalid fixture");
    }
    parcel[0] = src;
    tv[0] = virtual_temp(src, p0, press(src));
    for (let k = 1; k < 40; ++k) {
        parcel[k] = moist(parcel[(k - 1)], p[(k - 1)], p[k]);
        tv[k] = virtual_temp(parcel[k], p[k], press(parcel[k]));
    }
    let a = 0.0;
    let cape = 0.0;
    let cin = 0.0;
    let lfc = 0.0;
    let el = 0.0;
    for (let k = 1; k < 40; ++k) {
        let b = (tv[k] - virtual_temp(ts[k], p[k], (rh[k] * press(ts[k]))));
        let d = logdepth(p[(k - 1)], p[k]);
        let pa = (a > 0.0);
        let pb = (b > 0.0);
        let cross = ((pa != pb) ? (p[(k - 1)] * Math.exp(((-d) * split(a, b)))) : 0.0);
        let [pos, neg] = areas(a, b, d);
        cape += pos;
        if (lfc == 0.0) {
            cin += (pa ? 0.0 : neg);
            if (pa || pb) {
                lfc = (pa ? p[(k - 1)] : cross);
            }
        }
        if (pb) {
            el = 0.0;
        } else {
            if (pa) {
                el = cross;
            }
        }
        a = b;
    }
    return ((lfc > 0.0) ? ((0.001 * (cape - cin)) + (0.0001 * (lfc + el))) : 0.0);
}

function extinct(y) {
    if (y < 0.01) {
        return (y * (1.0 + (y * ((-0.5) + (y * (0.16666666666666666 + (y * (((-1) / 24) + (y * (0.008333333333333333 + (y * (((-1) / 720) + (y / 5040)))))))))))));
    }
    return (1.0 - Math.exp((-y)));
}

function thin(x, y, loss, back, up, down) {
    let l = (x * loss);
    let b = (x * back);
    let a = (l + b);
    let k2 = (l * (a + b));
    let s = (1.0 + (k2 * (0.16666666666666666 + (k2 * (0.008333333333333333 + (k2 / 5040))))));
    let c1 = (0.5 + (k2 * (0.041666666666666664 + (k2 * (0.001388888888888889 + (k2 / 40320))))));
    let cm = (k2 * c1);
    let tr = (1.0 / (1.0 + (cm + (a * s))));
    let re = (tr * (b * s));
    let ab = (tr * (cm + (l * s)));
    let d = (y * down);
    let u = (y * up);
    let cx = d;
    let cy = (-u);
    let cb = (-y);
    let sd = cx;
    let su = cy;
    let integral = (0.5 * (d - u));
    for (let n = 2; n < 11; ++n) {
        let ni = (1.0 / n);
        let nx = (ni * (((b * cy) - (a * cx)) + (d * cb)));
        let ny = (ni * (((a * cy) - (b * cx)) - (u * cb)));
        cb = (ni * ((-y) * cb));
        sd += nx;
        su += ny;
        integral += ((nx + ny) / (n + 1));
        cx = nx;
        cy = ny;
    }
    let ur = ((-su) * tr);
    let path = ((ur * (s + ((a + b) * c1))) + integral);
    let ad = (((0.5 * loss) * extinct(y)) + (l * path));
    return [re, tr, ab, ur, (sd + (re * (-su))), ad];
}

function scaled(x, y, loss, back, up, down) {
    if ((x <= 0.015625) && (y <= 0.03125)) {
        return thin(x, y, loss, back, up, down);
    }
    let [r, t, a, br, bd, ad] = scaled((0.5 * x), (0.5 * y), loss, back, up, down);
    let b = Math.exp(((-0.5) * y));
    let s = (t + a);
    let v = ((t / s) / (1.0 + r));
    let t2 = (t * v);
    let rb = (br * b);
    let ad2 = ((ad * (1.0 + b)) + ((a / s) * (bd + rb)));
    return [(r + (t2 * r)), t2, (a * (1.0 + (t / s))), (br + (v * ((r * bd) + rb))), ((b * bd) + (v * (bd + (r * rb)))), ad2];
}

function response(tau, w, g, mu) {
    if (!((tau > 0.0) && (w > 0.0) && (w <= 1.0) && (g > 0.0) && (g < 1.0))) throw new Error("invalid fixture");
    let df = ((1.0 - g) * (1.0 + g));
    let gt = (g / (1.0 + g));
    let ow = (w * df);
    let los = (1.0 - w);
    let s = (ow + los);
    let v = (ow / s);
    let l = (los / s);
    let b = ((0.75 * (v * (1.0 - gt))) - (0.25 * l));
    let f = (0.5 - (0.75 * (gt * mu)));
    let x = (tau * s);
    let y = (x / mu);
    let [rr, tt, aa, rd, td, ad] = scaled(x, y, (2.0 * l), ((b > 0.0) ? b : 0.0), (v * f), (v * (1.0 - f)));
    return [rr, tt, aa, rd, td, ad, Math.exp((-y))];
}

function radiation_cell(i, band) {
    let mu = (0.47 + (0.004 * (i % 19)));
    let albedo = (0.08 + (0.02 * (i % 13)));
    const rho = new Float64Array(61);
    const lose = new Float64Array(61);
    const beta = new Float64Array(61);
    const tab = new Float64Array(360);
    const up = new Float64Array(61);
    const down = new Float64Array(61);
    const beam = new Float64Array(61);
    const absorp = new Float64Array(60);
    rho[60] = albedo;
    lose[60] = (1.0 - albedo);
    beta[60] = albedo;
    for (let j0 = 0; j0 < 60; ++j0) {
        let j = (59 - j0);
        let x = (0.02 + (0.008 * (((j + i) + (3 * band)) % 40)));
        let w = (0.72 + (0.045 * (j % 6)));
        let g = (0.49 + (0.045 * ((j + band) % 7)));
        let [rr, tt, aa, rd, td, ad, b] = response(x, w, g, mu);
        let rb = rho[(j + 1)];
        let lb = lose[(j + 1)];
        let bb = beta[(j + 1)];
        let den = ((tt + aa) + (rr * lb));
        let v = (tt / den);
        rho[j] = (rr + ((tt * rb) * v));
        lose[j] = (aa + (v * (lb + (rb * aa))));
        beta[j] = (rd + (v * ((rb * td) + (bb * b))));
        let k = (6 * j);
        tab[k] = rr;
        tab[(k + 1)] = tt;
        tab[(k + 2)] = aa;
        tab[(k + 3)] = td;
        tab[(k + 4)] = b;
        tab[(k + 5)] = ad;
    }
    beam[0] = 1.0;
    for (let j = 0; j < 61; ++j) {
        up[j] = ((rho[j] * down[j]) + (beta[j] * beam[j]));
        if (j < 60) {
            let k = (6 * j);
            beam[(j + 1)] = (beam[j] * tab[(k + 4)]);
            let bs = (beta[(j + 1)] * beam[(j + 1)]);
            let aa = tab[(k + 2)];
            let den = ((tab[(k + 1)] + aa) + (tab[k] * lose[(j + 1)]));
            let d = (((tab[(k + 1)] * down[j]) + ((tab[(k + 3)] * beam[j]) + (tab[k] * bs))) / den);
            let u = ((rho[(j + 1)] * d) + bs);
            absorp[j] = ((tab[(k + 5)] * beam[j]) + ((aa * down[j]) + (aa * u)));
            down[(j + 1)] = d;
        }
    }
    let total = 0.0;
    for (let j = 0; j < 61; ++j) {
        let ab = ((j < 60) ? absorp[j] : 0.0);
        total += (up[j] + ((0.5 * (down[j] + beam[j])) + (2.0 * ab)));
    }
    return total;
}

function work(mode) {
    let total = 0.0;
    if (mode == 0) {
        for (let i = 0; i < 25000; ++i) {
            total += psychro_cell(i);
        }
    } else {
        if (mode == 1) {
            for (let i = 0; i < 2000; ++i) {
                total += sounding_cell(i);
            }
        } else {
            for (let i = 0; i < 500; ++i) {
                for (let band = 0; band < 3; ++band) {
                    total += radiation_cell(i, band);
                }
            }
        }
    }
    return Math.trunc((0.5 + (1000.0 * total)));
}

const name = process.argv[2];
const mode = ['psychro', 'sounding', 'radiation'].indexOf(name);
if (mode < 0) throw new Error('unknown workload');
// Calls exercise the native-number kernels before the first timed batch.
let guard = 0;
for (let i = 0; i < 500; i++) {
    guard += mode === 0 ? psychro_cell(i) : mode === 1 ? sounding_cell(i) : radiation_cell(i, i % 3);
}
if (!Number.isFinite(guard)) throw new Error('invalid warmup');
const warm = work(mode);
const start = performance.now();
const checksum = work(mode);
const elapsed = Math.round(1e6 * (performance.now() - start));
if (checksum !== warm) throw new Error('unstable checksum');
console.log(name, elapsed, checksum);
