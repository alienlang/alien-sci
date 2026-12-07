// Scalar binary64 atmospheric comparison arm. See baseline.py for the common algorithm.
#![allow(unused_parens)]
use std::time::Instant;

const E: [f64; 14] = [2.6264836340240917e-11, 1.8232522867668653e-08, 3.0290772846152594e-06, 0.0001835837919508657, 0.005316161392268461, 0.0881144041618458, 0.9423699642551805, 6.965760091147332, 37.666998017875926, 159.95360331809957, 561.9822563330814, 1689.4688985265, 4458.44710914939, 10545.480905921286];
const K: [f64; 14] = [-1.004399951265423, -0.5554980596814857, -0.28801300488756165, -0.13430897486099905, -0.05376054445420236, -0.02089051273796311, -0.019170950383433413, -0.03758806693420663, -0.06864517791747653, -0.10715447892169788, -0.149481027111531, -0.19305588246110725, -0.23605471404782422, -0.2771810191012113];

fn sat(temp: f64) -> (f64, f64) {
    let i: i64 = (((temp * 0.0625) as i64) - 7);
    let base: f64 = ((112 + (16 * i)) as f64);
    let d: f64 = (temp - base);
    let v: f64 = (d / (base * temp));
    let z: f64 = ((d / base) / (2.0 + (d / base)));
    let z2: f64 = (z * z);
    let l: f64 = ((2.0 * z) * (1.0 + (z2 * (0.3333333333333333 + (z2 * (0.2 + (z2 * (0.14285714285714285 + (z2 * (0.1111111111111111 + (z2 * (0.09090909090909091 + (z2 / (13 as f64))))))))))))));
    let h0: f64 = f64::tanh((0.0415 * (base - 218.8)));
    let hd: f64 = f64::tanh((0.0415 * d));
    let dh: f64 = ((hd * ((1.0 - h0) * (1.0 + h0))) / (1.0 + (h0 * hd)));
    let h: f64 = (h0 + dh);
    let db: f64 = (((1331.22 * v) - (9.44523 * l)) + (0.014025 * d));
    let da: f64 = (((6763.22 * v) - (4.21 * l)) + (0.000367 * d));
    let inv: f64 = (1.0 / temp);
    let inv2: f64 = (inv * inv);
    let ap: f64 = (((6763.22 * inv2) - (4.21 * inv)) + 0.000367);
    let bp: f64 = (((1331.22 * inv2) - (9.44523 * inv)) + 0.014025);
    let hp: f64 = (0.0415 * ((1.0 - h) * (1.0 + h)));
    let e: f64 = (if (temp == 273.16) { 611.657 } else { (E[i as usize] * f64::exp((da + ((dh * K[i as usize]) + (h * db))))) });
    return (e, (e * (ap + ((h * bp) + (hp * (K[i as usize] + db))))));
}

fn press(t0: f64) -> f64 {
    let (e, _) = sat(t0);
    return e;
}

fn ratio(p: f64, e: f64) -> f64 {
    return (0.621945 * (e / (p - e)));
}

fn residual(x: f64, kind: i64, temp: f64, p: f64, e0: f64, w: f64) -> (f64, f64) {
    let (e, de) = sat(x);
    if kind == 0 {
        return ((e - e0), de);
    }
    if kind == 1 {
        let ep: f64 = (e0 * f64::powf((x / temp), 3.497648493293851));
        return ((e - ep), (de - (ep * (3.497648493293851 / x))));
    }
    let c: f64 = (1004.0 + (1860.0 * w));
    let latent: f64 = (2501000.0 - (2326.0 * (x - 273.15)));
    let gap: f64 = (p - e);
    let dw: f64 = (0.621945 * (((p / (p - e0)) * (e - e0)) / gap));
    let der: f64 = ((0.621945 / gap) * ((p / gap) * de));
    return (((x - temp) + (dw * (latent / c))), (1.0 + (((latent * der) - (2326.0 * dw)) / c)));
}

fn root(kind: i64, temp: f64, p: f64, e: f64, w: f64) -> f64 {
    let mut lo: f64 = 123.0;
    let mut hi: f64 = temp;
    let (mut fl, _) = residual(lo, kind, temp, p, e, w);
    let (mut fh, _) = residual(hi, kind, temp, p, e, w);
    if fl == 0.0 {
        return lo;
    }
    if fh == 0.0 {
        return hi;
    }
    assert!(((fl < 0.0) && (fh > 0.0)));
    let mut x: f64 = (0.5 * (lo + hi));
    for i in 0..81 {
        let (f, df) = residual(x, kind, temp, p, e, w);
        if f == 0.0 {
            return x;
        }
        if f < 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        let mid: f64 = (lo + (0.5 * (hi - lo)));
        let y: f64 = (x - (f / df));
        if (mid == lo) || (mid == hi) || (i == 80) {
            (fl, _) = residual(lo, kind, temp, p, e, w);
            (fh, _) = residual(hi, kind, temp, p, e, w);
            return (if ((-fl) < fh) { lo } else { hi });
        }
        x = (if ((lo < y) && (y < hi)) { y } else { mid });
    }
    return x;
}

fn psychro_cell(i: i64) -> f64 {
    let temp: f64 = (268.0 + (0.067 * ((i % 811) as f64)));
    let p: f64 = (70000.0 + (137.0 * ((i % 251) as f64)));
    let rh: f64 = (0.15 + (0.001 * ((i % 850) as f64)));
    let es: f64 = press(temp);
    assert!(((p > es) && (0.0 <= rh) && (rh <= 1.0)));
    let e: f64 = (rh * es);
    let w: f64 = ratio(p, e);
    let tw: f64 = root(2, temp, p, e, w);
    let tl: f64 = root(1, temp, p, e, 0.0);
    let pl: f64 = (p * f64::powf((tl / temp), 3.497648493293851));
    let td: f64 = root(0, temp, p, e, 0.0);
    let bl: f64 = (56.0 + (1.0 / ((1.0 / (td - 56.0)) + (f64::ln((temp / td)) / 800.0))));
    let th: f64 = (temp * f64::powf((100000.0 / (p - e)), 0.2854));
    let x: f64 = (((0.28 * w) * f64::ln((temp / bl))) + ((((3036.0 / bl) - 1.78) * w) * (1.0 + (0.448 * w))));
    return (((0.001 * es) + tw) + ((0.001 * pl) + (tl + (th * f64::exp(x)))));
}

fn logdepth(p: f64, q: f64) -> f64 {
    let x: f64 = ((p - q) / q);
    let z: f64 = (1.0 + x);
    if z == 1.0 {
        return x;
    }
    return (if (x < 0.5) { (f64::ln(z) * (x / (z - 1.0))) } else { f64::ln((p / q)) });
}

fn slope(temp: f64, p: f64) -> f64 {
    let e: f64 = press(temp);
    assert!(((0.0 < e) && (e < p)));
    let wt: f64 = (0.621945 * (e / p));
    let dt: f64 = ((p - e) / p);
    return ((((287.05 * temp) * dt) + (2500000.0 * wt)) / ((1004.0 * dt) + ((13541739244.03414 / (temp * temp)) * wt)));
}

fn rk4(x: f64, p: f64, pm: f64, pe: f64, h: f64) -> f64 {
    let half: f64 = (0.5 * h);
    let k1: f64 = slope(x, p);
    let k2: f64 = slope((x + (half * k1)), pm);
    let k3: f64 = slope((x + (half * k2)), pm);
    let k4: f64 = slope((x + (h * k3)), pe);
    return (x + ((h / 6.0) * ((k1 + k4) + (2.0 * (k2 + k3)))));
}

fn advance(temp: f64, p: f64, q: f64, h: f64) -> f64 {
    let h2: f64 = (0.5 * h);
    let h4: f64 = (0.25 * h);
    let e8: f64 = f64::exp((0.125 * h));
    let p1: f64 = (p * e8);
    let p2: f64 = (p1 * e8);
    let p3: f64 = (p2 * e8);
    let p4: f64 = (p3 * e8);
    let p5: f64 = (p4 * e8);
    let p6: f64 = (p5 * e8);
    let p7: f64 = (p6 * e8);
    let v1: f64 = rk4(temp, p, p4, q, h);
    let v2: f64 = rk4(rk4(temp, p, p2, p4, h2), p4, p6, q, h2);
    let v3: f64 = rk4(rk4(rk4(rk4(temp, p, p1, p2, h4), p2, p3, p4, h4), p4, p5, p6, h4), p6, p7, q, h4);
    let a: f64 = ((v2 - v1) / 15.0);
    let b: f64 = ((v3 - v2) / 15.0);
    return (v3 + (((47.0 * b) - a) / 31.0));
}

fn moist(mut temp: f64, p: f64, q: f64) -> f64 {
    let d: f64 = logdepth(p, q);
    let n: i64 = (1 + ((64.0 * d) as i64));
    let h: f64 = ((-d) / (n as f64));
    for i in 0..n {
        let x: f64 = (if (i == 0) { p } else { (p * f64::exp(((i as f64) * h))) });
        let y: f64 = (if ((i + 1) == n) { q } else { (p * f64::exp((((i + 1) as f64) * h))) });
        temp = advance(temp, x, y, h);
    }
    return temp;
}

fn virtual_temp(temp: f64, p: f64, e: f64) -> f64 {
    return (temp / (1.0 - (0.378055 * (e / p))));
}

fn split(a: f64, b: f64) -> f64 {
    let aa: f64 = f64::abs(a);
    let bb: f64 = f64::abs(b);
    if aa > bb {
        return (1.0 / (1.0 + (bb / aa)));
    }
    let u: f64 = (aa / bb);
    return (u / (1.0 + u));
}

fn areas(a: f64, b: f64, d: f64) -> (f64, f64) {
    let half: f64 = (143.525 * d);
    let pa: bool = (a > 0.0);
    let pb: bool = (b > 0.0);
    if pa == pb {
        let v: f64 = ((half * a) + (half * b));
        if pa {
            return (v, 0.0);
        }
        return (0.0, v);
    }
    let x: f64 = split(a, b);
    let lo: f64 = (half * (x * a));
    let hi: f64 = (half * ((1.0 - x) * b));
    if pa {
        return (lo, hi);
    }
    return (hi, lo);
}

fn sounding_cell(i: i64) -> f64 {
    let p0: f64 = (100000.0 + (9.0 * ((i % 71) as f64)));
    let src: f64 = (302.0 + (0.012 * ((i % 73) as f64)));
    let mut p = [0.0_f64; 40];
    let mut ts = [0.0_f64; 40];
    let mut rh = [0.0_f64; 40];
    let mut tv = [0.0_f64; 40];
    let mut parcel = [0.0_f64; 40];
    for k in 0..40 {
        p[k as usize] = (p0 - (2300.0 * (k as f64)));
        ts[k as usize] = (if (k < 3) { (src + (0.3 * (k as f64))) } else { ((src - (2.78 * (k as f64))) + ((0.55 * (((k % 7) - 3) as f64)) + (if (k >= 35) { 13.0 } else { 0.0 }))) });
        rh[k as usize] = (if (k == 0) { 1.0 } else { (0.4 + (0.05 * ((k % 6) as f64))) });
        assert!(((p[k as usize] > press(ts[k as usize])) && (0.0 <= rh[k as usize]) && (rh[k as usize] <= 1.0)));
    }
    parcel[0 as usize] = src;
    tv[0 as usize] = virtual_temp(src, p0, press(src));
    for k in 1..40 {
        parcel[k as usize] = moist(parcel[(k - 1) as usize], p[(k - 1) as usize], p[k as usize]);
        tv[k as usize] = virtual_temp(parcel[k as usize], p[k as usize], press(parcel[k as usize]));
    }
    let mut a: f64 = 0.0;
    let mut cape: f64 = 0.0;
    let mut cin: f64 = 0.0;
    let mut lfc: f64 = 0.0;
    let mut el: f64 = 0.0;
    for k in 1..40 {
        let b: f64 = (tv[k as usize] - virtual_temp(ts[k as usize], p[k as usize], (rh[k as usize] * press(ts[k as usize]))));
        let d: f64 = logdepth(p[(k - 1) as usize], p[k as usize]);
        let pa: bool = (a > 0.0);
        let pb: bool = (b > 0.0);
        let cross: f64 = (if (pa != pb) { (p[(k - 1) as usize] * f64::exp(((-d) * split(a, b)))) } else { 0.0 });
        let (pos, neg) = areas(a, b, d);
        cape += pos;
        if lfc == 0.0 {
            cin += (if pa { 0.0 } else { neg });
            if pa || pb {
                lfc = (if pa { p[(k - 1) as usize] } else { cross });
            }
        }
        if pb {
            el = 0.0;
        } else {
            if pa {
                el = cross;
            }
        }
        a = b;
    }
    return (if (lfc > 0.0) { ((0.001 * (cape - cin)) + (0.0001 * (lfc + el))) } else { 0.0 });
}

fn extinct(y: f64) -> f64 {
    if y < 0.01 {
        return (y * (1.0 + (y * ((-0.5) + (y * (0.16666666666666666 + (y * ((((-1) as f64) / (24 as f64)) + (y * (0.008333333333333333 + (y * ((((-1) as f64) / (720 as f64)) + (y / (5040 as f64))))))))))))));
    }
    return (1.0 - f64::exp((-y)));
}

fn thin(x: f64, y: f64, loss: f64, back: f64, up: f64, down: f64) -> (f64, f64, f64, f64, f64, f64) {
    let l: f64 = (x * loss);
    let b: f64 = (x * back);
    let a: f64 = (l + b);
    let k2: f64 = (l * (a + b));
    let s: f64 = (1.0 + (k2 * (0.16666666666666666 + (k2 * (0.008333333333333333 + (k2 / (5040 as f64)))))));
    let c1: f64 = (0.5 + (k2 * (0.041666666666666664 + (k2 * (0.001388888888888889 + (k2 / (40320 as f64)))))));
    let cm: f64 = (k2 * c1);
    let tr: f64 = (1.0 / (1.0 + (cm + (a * s))));
    let re: f64 = (tr * (b * s));
    let ab: f64 = (tr * (cm + (l * s)));
    let d: f64 = (y * down);
    let u: f64 = (y * up);
    let mut cx: f64 = d;
    let mut cy: f64 = (-u);
    let mut cb: f64 = (-y);
    let mut sd: f64 = cx;
    let mut su: f64 = cy;
    let mut integral: f64 = (0.5 * (d - u));
    for n in 2..11 {
        let ni: f64 = (1.0 / (n as f64));
        let nx: f64 = (ni * (((b * cy) - (a * cx)) + (d * cb)));
        let ny: f64 = (ni * (((a * cy) - (b * cx)) - (u * cb)));
        cb = (ni * ((-y) * cb));
        sd += nx;
        su += ny;
        integral += ((nx + ny) / ((n + 1) as f64));
        cx = nx;
        cy = ny;
    }
    let ur: f64 = ((-su) * tr);
    let path: f64 = ((ur * (s + ((a + b) * c1))) + integral);
    let ad: f64 = (((0.5 * loss) * extinct(y)) + (l * path));
    return (re, tr, ab, ur, (sd + (re * (-su))), ad);
}

fn scaled(x: f64, y: f64, loss: f64, back: f64, up: f64, down: f64) -> (f64, f64, f64, f64, f64, f64) {
    if (x <= 0.015625) && (y <= 0.03125) {
        return thin(x, y, loss, back, up, down);
    }
    let (r, t, a, br, bd, ad) = scaled((0.5 * x), (0.5 * y), loss, back, up, down);
    let b: f64 = f64::exp(((-0.5) * y));
    let s: f64 = (t + a);
    let v: f64 = ((t / s) / (1.0 + r));
    let t2: f64 = (t * v);
    let rb: f64 = (br * b);
    let ad2: f64 = ((ad * (1.0 + b)) + ((a / s) * (bd + rb)));
    return ((r + (t2 * r)), t2, (a * (1.0 + (t / s))), (br + (v * ((r * bd) + rb))), ((b * bd) + (v * (bd + (r * rb)))), ad2);
}

fn response(tau: f64, w: f64, g: f64, mu: f64) -> (f64, f64, f64, f64, f64, f64, f64) {
    assert!(((tau > 0.0) && (w > 0.0) && (w <= 1.0) && (g > 0.0) && (g < 1.0)));
    let df: f64 = ((1.0 - g) * (1.0 + g));
    let gt: f64 = (g / (1.0 + g));
    let ow: f64 = (w * df);
    let los: f64 = (1.0 - w);
    let s: f64 = (ow + los);
    let v: f64 = (ow / s);
    let l: f64 = (los / s);
    let b: f64 = ((0.75 * (v * (1.0 - gt))) - (0.25 * l));
    let f: f64 = (0.5 - (0.75 * (gt * mu)));
    let x: f64 = (tau * s);
    let y: f64 = (x / mu);
    let (rr, tt, aa, rd, td, ad) = scaled(x, y, (2.0 * l), (if (b > 0.0) { b } else { 0.0 }), (v * f), (v * (1.0 - f)));
    return (rr, tt, aa, rd, td, ad, f64::exp((-y)));
}

fn radiation_cell(i: i64, band: i64) -> f64 {
    let mu: f64 = (0.47 + (0.004 * ((i % 19) as f64)));
    let albedo: f64 = (0.08 + (0.02 * ((i % 13) as f64)));
    let mut rho = [0.0_f64; 61];
    let mut lose = [0.0_f64; 61];
    let mut beta = [0.0_f64; 61];
    let mut tab = [0.0_f64; 360];
    let mut up = [0.0_f64; 61];
    let mut down = [0.0_f64; 61];
    let mut beam = [0.0_f64; 61];
    let mut absorp = [0.0_f64; 60];
    rho[60 as usize] = albedo;
    lose[60 as usize] = (1.0 - albedo);
    beta[60 as usize] = albedo;
    for j0 in 0..60 {
        let j: i64 = (59 - j0);
        let x: f64 = (0.02 + (0.008 * ((((j + i) + (3 * band)) % 40) as f64)));
        let w: f64 = (0.72 + (0.045 * ((j % 6) as f64)));
        let g: f64 = (0.49 + (0.045 * (((j + band) % 7) as f64)));
        let (rr, tt, aa, rd, td, ad, b) = response(x, w, g, mu);
        let rb: f64 = rho[(j + 1) as usize];
        let lb: f64 = lose[(j + 1) as usize];
        let bb: f64 = beta[(j + 1) as usize];
        let den: f64 = ((tt + aa) + (rr * lb));
        let v: f64 = (tt / den);
        rho[j as usize] = (rr + ((tt * rb) * v));
        lose[j as usize] = (aa + (v * (lb + (rb * aa))));
        beta[j as usize] = (rd + (v * ((rb * td) + (bb * b))));
        let k: i64 = (6 * j);
        tab[k as usize] = rr;
        tab[(k + 1) as usize] = tt;
        tab[(k + 2) as usize] = aa;
        tab[(k + 3) as usize] = td;
        tab[(k + 4) as usize] = b;
        tab[(k + 5) as usize] = ad;
    }
    beam[0 as usize] = 1.0;
    for j in 0..61 {
        up[j as usize] = ((rho[j as usize] * down[j as usize]) + (beta[j as usize] * beam[j as usize]));
        if j < 60 {
            let k: i64 = (6 * j);
            beam[(j + 1) as usize] = (beam[j as usize] * tab[(k + 4) as usize]);
            let bs: f64 = (beta[(j + 1) as usize] * beam[(j + 1) as usize]);
            let aa: f64 = tab[(k + 2) as usize];
            let den: f64 = ((tab[(k + 1) as usize] + aa) + (tab[k as usize] * lose[(j + 1) as usize]));
            let d: f64 = (((tab[(k + 1) as usize] * down[j as usize]) + ((tab[(k + 3) as usize] * beam[j as usize]) + (tab[k as usize] * bs))) / den);
            let u: f64 = ((rho[(j + 1) as usize] * d) + bs);
            absorp[j as usize] = ((tab[(k + 5) as usize] * beam[j as usize]) + ((aa * down[j as usize]) + (aa * u)));
            down[(j + 1) as usize] = d;
        }
    }
    let mut total: f64 = 0.0;
    for j in 0..61 {
        let ab: f64 = (if (j < 60) { absorp[j as usize] } else { 0.0 });
        total += (up[j as usize] + ((0.5 * (down[j as usize] + beam[j as usize])) + (2.0 * ab)));
    }
    return total;
}

fn work(mode: i64) -> i64 {
    let mut total: f64 = 0.0;
    if mode == 0 {
        for i in 0..25000 {
            total += psychro_cell(i);
        }
    } else {
        if mode == 1 {
            for i in 0..2000 {
                total += sounding_cell(i);
            }
        } else {
            for i in 0..500 {
                for band in 0..3 {
                    total += radiation_cell(i, band);
                }
            }
        }
    }
    return ((0.5 + (1000.0 * total)) as i64);
}

fn main() {
    let name = std::env::args().nth(1).expect("workload name");
    let mode = match name.as_str() { "psychro" => 0, "sounding" => 1, "radiation" => 2, _ => panic!("unknown workload") };
    let warm = std::hint::black_box(work(mode));
    let start = Instant::now();
    let checksum = std::hint::black_box(work(mode));
    let elapsed = start.elapsed().as_nanos();
    assert_eq!(warm, checksum);
    println!("{} {} {}", name, elapsed, checksum);
}
