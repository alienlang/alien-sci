//! Matched binary64 kernels: Householder/Francis, complex elimination and Smallwood.
#![allow(unused_parens, unused_mut)]
use std::{env, fs, time::Instant};
fn maxf(a: f64, b: f64) -> f64 { a.max(b) }
fn minf(a: f64, b: f64) -> f64 { a.min(b) }
fn absf(a: f64) -> f64 { a.abs() }
fn maxi(a: i32, b: i32) -> i32 { a.max(b) }
fn mini(a: i32, b: i32) -> i32 { a.min(b) }
fn sqrt(a: f64) -> f64 { a.sqrt() }
fn exp(a: f64) -> f64 { a.exp() }
fn sin(a: f64) -> f64 { a.sin() }
fn cos(a: f64) -> f64 { a.cos() }

fn bad_pivot() { panic!("unresolved complex pivot"); }

fn hessenberg(h: &mut [f64], n: i32) {
    let mut v = vec![0.0; n as usize];
    for k in 0..(n - 2) {
        let mut k1 = (k + 1);
        let mut sc = 0.0;
        for i in k1..n {
            sc = maxf(sc, absf(h[(((i * n) + k)) as usize]));
        }
        if (sc == 0.0) {
            continue;
        }
        let mut acc = 0.0;
        for i in k1..n {
            v[(i) as usize] = (h[(((i * n) + k)) as usize] / sc);
            acc = (acc + (v[(i) as usize] * v[(i) as usize]));
        }
        let mut norm = sqrt(acc);
        let mut x0 = v[(k1) as usize];
        let mut v0 = (x0 - (if (x0 < 0.0) { norm } else { -(norm) }));
        let mut iv = (1.0 / sqrt(((v0 * v0) + maxf(0.0, ((norm * norm) - (x0 * x0))))));
        v[(k1) as usize] = v0;
        for i in k1..n {
            v[(i) as usize] = (v[(i) as usize] * iv);
        }
        for j in k..n {
            let mut s = 0.0;
            for i in k1..n {
                s = (s + (v[(i) as usize] * h[(((i * n) + j)) as usize]));
            }
            s = (2.0 * s);
            for i in k1..n {
                h[(((i * n) + j)) as usize] = (h[(((i * n) + j)) as usize] - (s * v[(i) as usize]));
            }
        }
        for i in 0..n {
            let mut s = 0.0;
            for j in k1..n {
                s = (s + (h[(((i * n) + j)) as usize] * v[(j) as usize]));
            }
            s = (2.0 * s);
            for j in k1..n {
                h[(((i * n) + j)) as usize] = (h[(((i * n) + j)) as usize] - (s * v[(j) as usize]));
            }
        }
    }
}

fn chase(h: &mut [f64], n: i32, lo: i32, hi: i32, x0: f64, y0: f64, z0: f64) {
    let mut x = x0;
    let mut y = y0;
    let mut z = z0;
    for k in (lo - 1)..(hi - 1) {
        let mut r = (k + 1);
        let mut two = ((k + 3) > hi);
        if two {
            z = 0.0;
        }
        let mut sc = maxf(absf(x), maxf(absf(y), absf(z)));
        if (sc > 0.0) {
            let mut a = (x / sc);
            let mut b = (y / sc);
            let mut c = (z / sc);
            let mut norm = sqrt(((a * a) + ((b * b) + (c * c))));
            a = (a - (if (a < 0.0) { norm } else { -(norm) }));
            let mut iv = (1.0 / sqrt(((a * a) + ((b * b) + (c * c)))));
            a = (a * iv);
            b = (b * iv);
            c = (c * iv);
            for j in maxi(lo, k)..(hi + 1) {
                let mut p = ((r * n) + j);
                let mut third = (if two { 0.0 } else { h[((p + (2 * n))) as usize] });
                let mut s = (2.0 * ((a * h[(p) as usize]) + ((b * h[((p + n)) as usize]) + (c * third))));
                h[(p) as usize] = (h[(p) as usize] - (s * a));
                h[((p + n)) as usize] = (h[((p + n)) as usize] - (s * b));
                if !(two) {
                    h[((p + (2 * n))) as usize] = (third - (s * c));
                }
            }
            for i in lo..(mini((k + 4), hi) + 1) {
                let mut p = ((i * n) + r);
                let mut third = (if two { 0.0 } else { h[((p + 2)) as usize] });
                let mut s = (2.0 * ((a * h[(p) as usize]) + ((b * h[((p + 1)) as usize]) + (c * third))));
                h[(p) as usize] = (h[(p) as usize] - (s * a));
                h[((p + 1)) as usize] = (h[((p + 1)) as usize] - (s * b));
                if !(two) {
                    h[((p + 2)) as usize] = (third - (s * c));
                }
            }
            if (k >= lo) {
                h[((((r + 1) * n) + k)) as usize] = 0.0;
                if !(two) {
                    h[((((r + 2) * n) + k)) as usize] = 0.0;
                }
            }
        }
        if ((k + 1) < (hi - 1)) {
            x = h[((((r + 1) * n) + r)) as usize];
            y = h[((((r + 2) * n) + r)) as usize];
            z = (if ((r + 3) <= hi) { h[((((r + 3) * n) + r)) as usize] } else { 0.0 });
        }
    }
}

fn roots(h: &mut [f64], im: &mut [f64], n: i32) -> i32 {
    hessenberg(h, n);
    let mut hi = (n - 1);
    let mut itr = 0;
    let mut steps = 0;
    let mut count = 0;
    while (hi >= 0) {
        let mut lo = hi;
        while (lo > 0) {
            let mut sub = absf(h[((((lo * n) + lo) - 1)) as usize]);
            if (sub <= 1e-290) {
                break;
            }
            let mut a = h[(((((lo - 1) * n) + lo) - 1)) as usize];
            let mut b = h[(((lo * n) + lo)) as usize];
            let mut sup = absf(h[((((lo - 1) * n) + lo)) as usize]);
            let mut sc = (absf(a) + absf(b));
            if (sc == 0.0) {
                let mut prev = (if (lo > 1) { absf(h[(((((lo - 1) * n) + lo) - 2)) as usize]) } else { 0.0 });
                let mut nxt = (if (lo < hi) { absf(h[((((lo + 1) * n) + lo)) as usize]) } else { 0.0 });
                sc = (prev + nxt);
                if (sc == 0.0) {
                    sc = sup;
                }
            }
            if ((sc > 0.0) && (sub <= (2.220446049250313e-16 * sc))) {
                let mut ab = maxf(sub, sup);
                let mut ba = minf(sub, sup);
                let mut aa = maxf(absf(b), absf((a - b)));
                let mut bb = minf(absf(b), absf((a - b)));
                let mut s = (aa + ab);
                if ((itr >= 20) || (s == 0.0) || ((ba * (ab / s)) <= maxf(1e-290, (2.220446049250313e-16 * (bb * (aa / s)))))) {
                    break;
                }
            }
            lo = (lo - 1);
        }
        if (lo == hi) {
            hi = (hi - 1);
            itr = 0;
            continue;
        }
        let mut m = (hi - 1);
        let mut a = h[(((m * n) + m)) as usize];
        let mut b = h[(((m * n) + hi)) as usize];
        let mut c = h[(((hi * n) + m)) as usize];
        let mut d = h[(((hi * n) + hi)) as usize];
        if (lo == m) {
            let mut sc = maxf(maxf(absf(a), absf(b)), maxf(absf(c), absf(d)));
            if (sc > 0.0) {
                let mut hd = ((0.5 * (a - d)) / sc);
                let mut disc = ((hd * hd) + ((b / sc) * (c / sc)));
                if (disc < 0.0) {
                    im[(count) as usize] = (sc * sqrt(-(disc)));
                    count = (count + 1);
                }
            }
            hi = (hi - 2);
            itr = 0;
            continue;
        }
        let mut tr = (a + d);
        let mut det = ((a * d) - (b * c));
        if ((itr > 0) && ((itr % 10) == 0)) {
            let mut ex = (absf(c) + absf(h[(((m * n) + (m - 1))) as usize]));
            let mut p = (d + ((if ((itr % 20) == 0) { -(0.75) } else { 0.75 }) * ex));
            tr = (2.0 * p);
            det = ((p * p) + (0.4375 * (ex * ex)));
        }
        let mut h0 = h[(((lo * n) + lo)) as usize];
        let mut h1 = h[((((lo + 1) * n) + lo)) as usize];
        chase(h, n, lo, hi, (((h0 * (h0 - tr)) + det) + (h[((((lo * n) + lo) + 1)) as usize] * h1)), (h1 * ((h0 + h[(((((lo + 1) * n) + lo) + 1)) as usize]) - tr)), (h1 * h[(((((lo + 2) * n) + lo) + 1)) as usize]));
        itr = (itr + 1);
        steps = (steps + 1);
        if (steps >= (40 * n)) {
            return -(1);
        }
    }
    return count;
}

fn companion(fx: &[f64], h: &mut [f64], n: i32, w: f64) -> f64 {
    let mut nn = (n * n);
    let mut sx = (2 * n);
    let mut dm = 0.0;
    let mut km = 0.0;
    for i in 0..nn {
        dm = maxf(dm, absf((fx[(((4 * nn) + i)) as usize] + (w * fx[(((6 * nn) + i)) as usize]))));
        km = maxf(km, absf(fx[(((5 * nn) + i)) as usize]));
    }
    let mut s = maxf(dm, sqrt(km));
    for i in 0..(sx * sx) {
        h[(i) as usize] = 0.0;
    }
    for i in 0..n {
        h[((((i * sx) + n) + i)) as usize] = 1.0;
        for j in 0..n {
            let mut p = ((i * n) + j);
            let mut q = (((i + n) * sx) + j);
            h[(q) as usize] = ((-(fx[(((5 * nn) + p)) as usize]) / s) / s);
            h[((q + n)) as usize] = (-((fx[(((4 * nn) + p)) as usize] + (w * fx[(((6 * nn) + p)) as usize]))) / s);
        }
    }
    return s;
}

fn response(fx: &[f64], x: &mut [f64], a: &mut [f64], n: i32, w: f64) {
    let mut nn = (n * n);
    let mut st = (2 * (n + 1));
    let mut ww = (w * w);
    for i in 0..n {
        for j in 0..n {
            let mut p = ((i * n) + j);
            let mut q = ((i * st) + (2 * j));
            a[(q) as usize] = (fx[(((2 * nn) + p)) as usize] - (ww * fx[(p) as usize]));
            a[((q + 1)) as usize] = (w * (fx[((nn + p)) as usize] + (w * fx[(((3 * nn) + p)) as usize])));
        }
        a[(((i * st) + (2 * n))) as usize] = (if (i == 8) { (0.0001 * ww) } else { 0.0 });
        a[((((i * st) + (2 * n)) + 1)) as usize] = (if (i == 9) { (-(0.0001) * ww) } else { 0.0 });
    }
    let mut scales = vec![0.0; n as usize];
    for i in 0..n {
        let mut row = 0.0;
        for j in 0..n {
            let mut p = ((i * st) + (2 * j));
            row = maxf(row, maxf(absf(a[(p) as usize]), absf(a[((p + 1)) as usize])));
        }
        scales[(i) as usize] = row;
    }
    for k in 0..n {
        let mut ip = k;
        let mut sc = 0.0;
        for i in k..n {
            let mut p = ((i * st) + (2 * k));
            let mut size = maxf(absf(a[(p) as usize]), absf(a[((p + 1)) as usize]));
            if ((size > sc) && (scales[(i) as usize] > 0.0) && ((size / scales[(i) as usize]) > 1e-13)) {
                ip = i;
                sc = size;
            }
        }
        if (sc == 0.0) {
            bad_pivot();
        }
        if (ip != k) {
            let mut row = scales[(k) as usize];
            scales[(k) as usize] = scales[(ip) as usize];
            scales[(ip) as usize] = row;
            for j in 0..st {
                let mut b = a[(((k * st) + j)) as usize];
                a[(((k * st) + j)) as usize] = a[(((ip * st) + j)) as usize];
                a[(((ip * st) + j)) as usize] = b;
            }
        }
        let mut q = ((k * st) + (2 * k));
        let mut u = (a[(q) as usize] / sc);
        let mut v = (a[((q + 1)) as usize] / sc);
        let mut d = ((u * u) + (v * v));
        u = (u / d);
        v = (v / d);
        for i in (k + 1)..n {
            let mut p = ((i * st) + (2 * k));
            let mut ar = (a[(p) as usize] / sc);
            let mut ai = (a[((p + 1)) as usize] / sc);
            let mut xr = ((ar * u) + (ai * v));
            let mut xi = ((ai * u) - (ar * v));
            for j in (k + 1)..(n + 1) {
                p = ((i * st) + (2 * j));
                let mut t = ((k * st) + (2 * j));
                a[(p) as usize] = (a[(p) as usize] - ((xr * a[(t) as usize]) - (xi * a[((t + 1)) as usize])));
                a[((p + 1)) as usize] = (a[((p + 1)) as usize] - ((xr * a[((t + 1)) as usize]) + (xi * a[(t) as usize])));
            }
        }
    }
    for k in 0..n {
        let mut i = ((n - 1) - k);
        let mut rr = a[(((i * st) + (2 * n))) as usize];
        let mut ii = a[((((i * st) + (2 * n)) + 1)) as usize];
        for j in (i + 1)..n {
            let mut p = ((i * st) + (2 * j));
            rr = (rr - ((a[(p) as usize] * x[((2 * j)) as usize]) - (a[((p + 1)) as usize] * x[(((2 * j) + 1)) as usize])));
            ii = (ii - ((a[(p) as usize] * x[(((2 * j) + 1)) as usize]) + (a[((p + 1)) as usize] * x[((2 * j)) as usize])));
        }
        let mut p = ((i * st) + (2 * i));
        let mut sc = maxf(absf(a[(p) as usize]), absf(a[((p + 1)) as usize]));
        let mut u = (a[(p) as usize] / sc);
        let mut v = (a[((p + 1)) as usize] / sc);
        let mut d = ((u * u) + (v * v));
        let mut r0 = (rr / sc);
        let mut i0 = (ii / sc);
        x[((2 * i)) as usize] = (((r0 * u) + (i0 * v)) / d);
        x[(((2 * i) + 1)) as usize] = (((i0 * u) - (r0 * v)) / d);
    }
}

fn shock(samples: &[f64], out: &mut [f64], n: i32, hz: f64) {
    let mut x0 = (6.283185307179586 * (0.00048828125 * hz));
    let mut a = (x0 * 0.05);
    let mut b = (x0 * sqrt(((1.0 - 0.05) * (1.0 + 0.05))));
    let mut e = exp(-(a));
    let mut l = (1.0 - e);
    let mut si = (sin(b) / b);
    let mut om = (1.0 - si);
    let mut sc = (si - cos(b));
    let mut h = sin((0.5 * b));
    let mut dc = ((l * l) + ((4.0 * e) * (h * h)));
    let mut b0 = (l + (e * om));
    let mut b1 = ((2.0 * e) * sc);
    let mut b2 = (e * (om - l));
    let mut a1 = 0.0;
    let mut a2 = 0.0;
    let mut y = 0.0;
    let mut dy = 0.0;
    let mut pos = 0.0;
    let mut neg = 0.0;
    for i in 0..n {
        let mut x = samples[(i) as usize];
        let mut u = ((b0 * x) + ((b1 * a1) + (b2 * a2)));
        dy = ((((e * e) * dy) - (dc * y)) + u);
        y = (y + dy);
        pos = maxf(pos, y);
        neg = maxf(neg, -(y));
        a2 = a1;
        a1 = x;
    }
    out[(0) as usize] = maxf(pos, neg);
    out[(1) as usize] = pos;
    out[(2) as usize] = neg;
}

fn hash(mut h:u32, xs:&[f64], scale:f64) -> u32 {
    for &x in xs {
        let q=x*scale+0.25;
        assert!(q.is_finite() && q >= -2147483648.0 && q <= 2147483647.0);
        h=(h^(q as i32 as u32)).wrapping_mul(16777619);
    }
    h
}
fn main() {
    let args:Vec<String>=env::args().collect();
    assert_eq!(args.len(),3);
    let fx:Vec<f64>=fs::read_to_string(&args[2]).unwrap().split_whitespace().map(|x|x.parse::<f64>().unwrap()).collect();
    assert_eq!(fx.len(),4032);
    let samples:Vec<f64>=(0..4096).map(|i| (i%257-128) as f64/128.0).collect();
    let (mut a,mut x)=([0.0;2304],[0.0;48]);
    let mut h=2166136261;
    let t=Instant::now();
    match args[1].as_str() {
        "campbell" => for i in 0..40 {
            let s=companion(&fx,&mut a,24,(60.0+60.0*i as f64)*0.10471975511965977);
            assert_eq!(roots(&mut a,&mut x,48),24);
            for y in &mut x[..24] { *y *= s; }
            x[..24].sort_unstable_by(f64::total_cmp);
            h=hash(h,&x[..24],1000.0);
        },
        "frf" => for i in 0..2000 {
            response(&fx,&mut x,&mut a,24,10.0+0.5*i as f64);
            h=hash(h,&x,100000.0);
        },
        "srs" => for i in 0..100 {
            shock(&samples,&mut x,4096,10.0+4.0*i as f64);
            h=hash(h,&x[..3],1000000.0);
        },
        _ => panic!("unknown workload"),
    }
    println!("{:.9} {}",t.elapsed().as_secs_f64()*1000.0,h);
}
