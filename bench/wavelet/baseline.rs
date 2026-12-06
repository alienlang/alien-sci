// bench/wavelet/baseline.rs -- Rust (-O -C target-cpu=native) reference arm for the 6-language wavelet benchmark.
use std::convert::TryInto;
use std::env;
use std::fs::File;
use std::io::{Read, Write};
use std::thread;
use std::time::Instant;

const DB4_HD: [f64; 8] = [
    -0.010597401785069032, 0.032883011666885197, 0.030841381835560764, -0.18703481171909309,
    -0.027983769416859854, 0.63088076792985892, 0.71484657055291567, 0.23037781330889651,
];
const DB4_GD: [f64; 8] = [
    -0.23037781330889651, 0.71484657055291567, -0.63088076792985892, -0.027983769416859854,
     0.18703481171909309, 0.030841381835560764, -0.032883011666885197, -0.010597401785069032,
];
const DB4_HR: [f64; 8] = [
     0.23037781330889651, 0.71484657055291567, 0.63088076792985892, -0.027983769416859854,
    -0.18703481171909309, 0.030841381835560764, 0.032883011666885197, -0.010597401785069032,
];
const DB4_GR: [f64; 8] = [
    -0.010597401785069032, -0.032883011666885197, 0.030841381835560764, 0.18703481171909309,
    -0.027983769416859854, -0.63088076792985892, 0.71484657055291567, -0.23037781330889651,
];

const C97_A: f64 = -1.5861343420599237;
const C97_B: f64 = -0.052980118572961414;
const C97_G: f64 =  0.88291107553093329;
const C97_D: f64 =  0.44350685204397117;
const C97_K: f64 =  1.1496043988602411;
const C97_IK: f64 = 0.86986445162478132;

fn read_bin(dir: &str, name: &str) -> Vec<f64> {
    let mut f = File::open(format!("{}/{}", dir, name)).unwrap();
    let mut bytes = Vec::new();
    f.read_to_end(&mut bytes).unwrap();
    let n = bytes.len() / 8;
    let mut out = Vec::with_capacity(n);
    for chunk in bytes.chunks_exact(8) {
        out.push(f64::from_le_bytes(chunk.try_into().unwrap()));
    }
    out
}

fn write_bin(dir: &str, wl: &str, v: &[f64]) {
    let mut f = File::create(format!("{}/out_rust_{}.bin", dir, wl)).unwrap();
    let mut bytes = Vec::with_capacity(v.len() * 8);
    for &x in v {
        bytes.extend_from_slice(&x.to_le_bytes());
    }
    f.write_all(&bytes).unwrap();
}

fn qcheck(v: &[f64]) -> i64 {
    let mut acc = 0.0f64;
    for (i, &x) in v.iter().enumerate() {
        acc += ((i % 97) + 1) as f64 * x;
    }
    let scaled = (acc / (v.len() as f64)) * 1e6;
    if scaled < 0.0 { (scaled - 0.5) as i64 } else { (scaled + 0.5) as i64 }
}

#[inline(always)]
fn sym_at(x: &[f64], i: isize) -> f64 {
    let n = x.len() as isize;
    if i >= 0 && i < n { return x[i as usize]; }
    let p = 2 * n;
    let mut r = i % p;
    if r < 0 { r += p; }
    if r < n { x[r as usize] } else { x[(p - 1 - r) as usize] }
}

fn dwt1d_db4(x: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let n = x.len();
    let m_len = (n + 7) / 2;
    let m_left = 3.min(m_len);
    let m_right = (n / 2).max(m_left).min(m_len);
    let mut ca = vec![0.0f64; m_len];
    let mut cd = vec![0.0f64; m_len];
    for m in 0..m_left {
        let p = (2 * m + 1) as isize;
        let (mut sa, mut sd) = (0.0, 0.0);
        for k in 0..8 {
            let v = sym_at(x, p - k as isize);
            sa += DB4_HD[k] * v; sd += DB4_GD[k] * v;
        }
        ca[m] = sa; cd[m] = sd;
    }
    for m in m_left..m_right {
        let p = 2 * m + 1;
        let (s7, s6, s5, s4) = (x[p], x[p-1], x[p-2], x[p-3]);
        let (s3, s2, s1, s0) = (x[p-4], x[p-5], x[p-6], x[p-7]);
        ca[m] = ((DB4_HD[0]*s7 + DB4_HD[1]*s6) + (DB4_HD[2]*s5 + DB4_HD[3]*s4))
              + ((DB4_HD[4]*s3 + DB4_HD[5]*s2) + (DB4_HD[6]*s1 + DB4_HD[7]*s0));
        cd[m] = ((DB4_GD[0]*s7 + DB4_GD[1]*s6) + (DB4_GD[2]*s5 + DB4_GD[3]*s4))
              + ((DB4_GD[4]*s3 + DB4_GD[5]*s2) + (DB4_GD[6]*s1 + DB4_GD[7]*s0));
    }
    for m in m_right..m_len {
        let p = (2 * m + 1) as isize;
        let (mut sa, mut sd) = (0.0, 0.0);
        for k in 0..8 {
            let v = sym_at(x, p - k as isize);
            sa += DB4_HD[k] * v; sd += DB4_GD[k] * v;
        }
        ca[m] = sa; cd[m] = sd;
    }
    (ca, cd)
}

fn idwt1d_db4(ca: &[f64], cd: &[f64], out_n: usize) -> Vec<f64> {
    let mut y = vec![0.0f64; out_n];
    let pairs = out_n / 2;
    for r in 0..pairs {
        let (a0, a1, a2, a3) = (ca[r+3], ca[r+2], ca[r+1], ca[r]);
        let (d0, d1, d2, d3) = (cd[r+3], cd[r+2], cd[r+1], cd[r]);
        y[2*r]   = ((a0*DB4_HR[0] + d0*DB4_GR[0]) + (a1*DB4_HR[2] + d1*DB4_GR[2]))
                 + ((a2*DB4_HR[4] + d2*DB4_GR[4]) + (a3*DB4_HR[6] + d3*DB4_GR[6]));
        y[2*r+1] = ((a0*DB4_HR[1] + d0*DB4_GR[1]) + (a1*DB4_HR[3] + d1*DB4_GR[3]))
                 + ((a2*DB4_HR[5] + d2*DB4_GR[5]) + (a3*DB4_HR[7] + d3*DB4_GR[7]));
    }
    if out_n & 1 == 1 {
        let r = pairs;
        let (a0, a1, a2, a3) = (ca[r+3], ca[r+2], ca[r+1], ca[r]);
        let (d0, d1, d2, d3) = (cd[r+3], cd[r+2], cd[r+1], cd[r]);
        y[2*r] = ((a0*DB4_HR[0] + d0*DB4_GR[0]) + (a1*DB4_HR[2] + d1*DB4_GR[2]))
               + ((a2*DB4_HR[4] + d2*DB4_GR[4]) + (a3*DB4_HR[6] + d3*DB4_GR[6]));
    }
    y
}

fn run_dwt1d(x: &[f64]) -> Vec<f64> {
    let mut cur = x.to_vec();
    let mut ds: Vec<Vec<f64>> = Vec::with_capacity(6);
    let mut lens = [0usize; 6];
    for lv in 0..6 {
        lens[lv] = cur.len();
        let (ca, cd) = dwt1d_db4(&cur);
        ds.push(cd);
        cur = ca;
    }
    let ca6 = cur.clone();
    for lv in (0..6).rev() {
        cur = idwt1d_db4(&cur, &ds[lv], lens[lv]);
    }
    for i in 0..ca6.len() { cur[i] += 0.5 * ca6[i]; }
    cur
}

fn cdf97_1d_fwd(row: &mut [f64], tmp: &mut [f64]) {
    let n = row.len();
    if n <= 1 { return; }
    let ns = (n + 1) / 2;
    let nd = n / 2;
    let (s, d) = tmp[..n].split_at_mut(ns);
    for k in 0..nd { s[k] = row[2*k]; d[k] = row[2*k+1]; }
    if ns > nd { s[nd] = row[2*nd]; }
    for k in 0..nd { d[k] += C97_A * (s[k] + s[(k+1).min(ns-1)]); }
    for k in 0..ns { s[k] += C97_B * (d[k.saturating_sub(1)] + d[k.min(nd-1)]); }
    for k in 0..nd { d[k] += C97_G * (s[k] + s[(k+1).min(ns-1)]); }
    for k in 0..ns { s[k] += C97_D * (d[k.saturating_sub(1)] + d[k.min(nd-1)]); }
    for k in 0..ns { row[k] = s[k] * C97_K; }
    for k in 0..nd { row[ns + k] = d[k] * C97_IK; }
}

fn cdf97_1d_inv(row: &mut [f64], tmp: &mut [f64]) {
    let n = row.len();
    if n <= 1 { return; }
    let ns = (n + 1) / 2;
    let nd = n / 2;
    let (s, d) = tmp[..n].split_at_mut(ns);
    for k in 0..ns { s[k] = row[k] * C97_IK; }
    for k in 0..nd { d[k] = row[ns + k] * C97_K; }
    for k in 0..ns { s[k] -= C97_D * (d[k.saturating_sub(1)] + d[k.min(nd-1)]); }
    for k in 0..nd { d[k] -= C97_G * (s[k] + s[(k+1).min(ns-1)]); }
    for k in 0..ns { s[k] -= C97_B * (d[k.saturating_sub(1)] + d[k.min(nd-1)]); }
    for k in 0..nd { d[k] -= C97_A * (s[k] + s[(k+1).min(ns-1)]); }
    for k in 0..nd { row[2*k] = s[k]; row[2*k+1] = d[k]; }
    if ns > nd { row[2*nd] = s[nd]; }
}

fn lift_col_strip(mat: &[f64], stride: usize, ah: usize, c0: usize, sw: usize, inv: bool) -> Vec<f64> {
    let ns = (ah + 1) / 2;
    let nd = ah / 2;
    let mut sbuf = vec![0.0f64; ah * sw];
    if !inv {
        for r in 0..nd {
            sbuf[r*sw..(r+1)*sw].copy_from_slice(&mat[2*r*stride+c0..2*r*stride+c0+sw]);
            sbuf[(ns+r)*sw..(ns+r+1)*sw].copy_from_slice(&mat[(2*r+1)*stride+c0..(2*r+1)*stride+c0+sw]);
        }
        if ns > nd { sbuf[nd*sw..(nd+1)*sw].copy_from_slice(&mat[2*nd*stride+c0..2*nd*stride+c0+sw]); }
        let (s, d) = sbuf.split_at_mut(ns * sw);
        for r in 0..nd {
            let a = &s[r*sw..(r+1)*sw]; let b = &s[((r+1).min(ns-1))*sw..(((r+1).min(ns-1))+1)*sw];
            let o = &mut d[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] += C97_A * (a[c] + b[c]); }
        }
        for r in 0..ns {
            let a = &d[r.saturating_sub(1)*sw..(r.saturating_sub(1)+1)*sw];
            let b = &d[r.min(nd-1)*sw..(r.min(nd-1)+1)*sw];
            let o = &mut s[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] += C97_B * (a[c] + b[c]); }
        }
        for r in 0..nd {
            let a = &s[r*sw..(r+1)*sw]; let b = &s[((r+1).min(ns-1))*sw..(((r+1).min(ns-1))+1)*sw];
            let o = &mut d[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] += C97_G * (a[c] + b[c]); }
        }
        for r in 0..ns {
            let a = &d[r.saturating_sub(1)*sw..(r.saturating_sub(1)+1)*sw];
            let b = &d[r.min(nd-1)*sw..(r.min(nd-1)+1)*sw];
            let o = &mut s[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] += C97_D * (a[c] + b[c]); }
        }
        for x in s.iter_mut() { *x *= C97_K; }
        for x in d.iter_mut() { *x *= C97_IK; }
    } else {
        for r in 0..ah {
            sbuf[r*sw..(r+1)*sw].copy_from_slice(&mat[r*stride+c0..r*stride+c0+sw]);
        }
        let (s, d) = sbuf.split_at_mut(ns * sw);
        for x in s.iter_mut() { *x *= C97_IK; }
        for x in d.iter_mut() { *x *= C97_K; }
        for r in 0..ns {
            let a = &d[r.saturating_sub(1)*sw..(r.saturating_sub(1)+1)*sw];
            let b = &d[r.min(nd-1)*sw..(r.min(nd-1)+1)*sw];
            let o = &mut s[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] -= C97_D * (a[c] + b[c]); }
        }
        for r in 0..nd {
            let a = &s[r*sw..(r+1)*sw]; let b = &s[((r+1).min(ns-1))*sw..(((r+1).min(ns-1))+1)*sw];
            let o = &mut d[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] -= C97_G * (a[c] + b[c]); }
        }
        for r in 0..ns {
            let a = &d[r.saturating_sub(1)*sw..(r.saturating_sub(1)+1)*sw];
            let b = &d[r.min(nd-1)*sw..(r.min(nd-1)+1)*sw];
            let o = &mut s[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] -= C97_B * (a[c] + b[c]); }
        }
        for r in 0..nd {
            let a = &s[r*sw..(r+1)*sw]; let b = &s[((r+1).min(ns-1))*sw..(((r+1).min(ns-1))+1)*sw];
            let o = &mut d[r*sw..(r+1)*sw];
            for c in 0..sw { o[c] -= C97_A * (a[c] + b[c]); }
        }
    }
    sbuf
}

fn cdf97_2d_step(mat: &mut [f64], stride: usize, ah: usize, aw: usize, inv: bool, nt: usize) {
    let row_pass = |m: &mut [f64]| {
        if nt <= 1 || ah < 16 {
            let mut tmp = vec![0.0f64; aw];
            for r in 0..ah {
                let slice = &mut m[r*stride..r*stride+aw];
                if inv { cdf97_1d_inv(slice, &mut tmp); } else { cdf97_1d_fwd(slice, &mut tmp); }
            }
        } else {
            let rows_per = (ah + nt - 1) / nt;
            thread::scope(|sc| {
                for chunk in m[..ah*stride].chunks_mut(rows_per * stride) {
                    sc.spawn(move || {
                        let mut tmp = vec![0.0f64; aw];
                        for row in chunk.chunks_mut(stride) {
                            if inv { cdf97_1d_inv(&mut row[..aw], &mut tmp); }
                            else { cdf97_1d_fwd(&mut row[..aw], &mut tmp); }
                        }
                    });
                }
            });
        }
    };
    let col_pass = |m: &mut [f64]| {
        let n_strips = if aw < 64 { 1 } else if aw >= 512 { 16 } else { 8 };
        let ranges: Vec<(usize, usize)> = (0..n_strips).map(|i| {
            let c0 = (i * aw) / n_strips; let c1 = ((i + 1) * aw) / n_strips; (c0, c1 - c0)
        }).collect();
        let strips: Vec<Vec<f64>> = if nt <= 1 || ah < 16 || n_strips <= 1 {
            ranges.iter().map(|&(c0, sw)| lift_col_strip(m, stride, ah, c0, sw, inv)).collect()
        } else {
            let m_ref: &[f64] = m;
            thread::scope(|sc| {
                let mut handles = Vec::new();
                for ti in 0..nt {
                    let r0 = (ti * n_strips) / nt; let r1 = ((ti + 1) * n_strips) / nt;
                    let rgs = &ranges[r0..r1];
                    handles.push(sc.spawn(move || {
                        rgs.iter().map(|&(c0, sw)| lift_col_strip(m_ref, stride, ah, c0, sw, inv)).collect::<Vec<_>>()
                    }));
                }
                let mut all = Vec::with_capacity(n_strips);
                for h in handles { all.extend(h.join().unwrap()); }
                all
            })
        };
        let ns = (ah + 1) / 2; let nd = ah / 2;
        for (&(c0, sw), blk) in ranges.iter().zip(strips.iter()) {
            if !inv {
                for r in 0..ah { m[r*stride+c0..r*stride+c0+sw].copy_from_slice(&blk[r*sw..(r+1)*sw]); }
            } else {
                for r in 0..nd {
                    m[2*r*stride+c0..2*r*stride+c0+sw].copy_from_slice(&blk[r*sw..(r+1)*sw]);
                    m[(2*r+1)*stride+c0..(2*r+1)*stride+c0+sw].copy_from_slice(&blk[(ns+r)*sw..(ns+r+1)*sw]);
                }
                if ns > nd { m[2*nd*stride+c0..2*nd*stride+c0+sw].copy_from_slice(&blk[nd*sw..(nd+1)*sw]); }
            }
        }
    };
    if !inv { row_pass(mat); col_pass(mat); } else { col_pass(mat); row_pass(mat); }
}

fn run_cdf97_2d(img: &[f64], h: usize, w: usize, levels: usize, nt: usize) -> Vec<f64> {
    let mut fwd = img.to_vec();
    let (mut ah, mut aw) = (h, w);
    for _ in 0..levels {
        cdf97_2d_step(&mut fwd, w, ah, aw, false, nt);
        ah = (ah + 1) / 2; aw = (aw + 1) / 2;
    }
    let mut inv = fwd.clone();
    for lv in (0..levels).rev() {
        let (mut lh, mut lw) = (h, w);
        for _ in 0..lv { lh = (lh + 1) / 2; lw = (lw + 1) / 2; }
        cdf97_2d_step(&mut inv, w, lh, lw, true, nt);
    }
    fwd.iter().zip(inv.iter()).map(|(&a, &b)| a + 0.5 * b).collect()
}

fn fft_radix2_fwd(re: &mut [f64], im: &mut [f64], tw_re: &[f64], tw_im_inv: &[f64]) {
    let n = re.len();
    let mut j = 0usize;
    for i in 1..n {
        let mut bit = n >> 1;
        while j & bit != 0 { j ^= bit; bit >>= 1; }
        j ^= bit;
        if i < j { re.swap(i, j); im.swap(i, j); }
    }
    let mut len = 2;
    while len <= n {
        let half = len >> 1;
        let step = n / len;
        let mut i = 0;
        while i < n {
            for k in 0..half {
                let ti = k * step;
                let wr = tw_re[ti];
                let wi = -tw_im_inv[ti];
                let u = i + k; let v = u + half;
                let vr = re[v] * wr - im[v] * wi;
                let vi = re[v] * wi + im[v] * wr;
                re[v] = re[u] - vr; im[v] = im[u] - vi;
                re[u] += vr; im[u] += vi;
            }
            i += len;
        }
        len <<= 1;
    }
}

fn gauss_band_fwd(psi: &mut [f64], k_start: usize, k_end: usize, step: f64, center: f64, scale: f64, q: f64) {
    let mut g = 0.0; let mut r = 0.0; let mut cnt = 0usize;
    for k in k_start..=k_end {
        if cnt == 0 {
            let du = (k as f64) * step - center;
            let du2 = du * du;
            g = if du2 < 90.0 { scale * (-0.5 * du2).exp() } else { 0.0 };
            r = (-step * du - 0.5 * step * step).exp();
            cnt = 31;
        } else {
            cnt -= 1;
        }
        psi[k] += g;
        g *= r;
        r *= q;
    }
}

fn gauss_band_bwd(psi: &mut [f64], k_start: usize, k_lo: usize, step: f64, center: f64, scale: f64, q: f64) {
    let mut g = 0.0; let mut r = 0.0; let mut cnt = 0usize;
    let mut k = k_start;
    loop {
        if cnt == 0 {
            let du = center - (k as f64) * step;
            let du2 = du * du;
            g = if du2 < 90.0 { scale * (-0.5 * du2).exp() } else { 0.0 };
            r = (-step * du - 0.5 * step * step).exp();
            cnt = 31;
        } else {
            cnt -= 1;
        }
        psi[k] += g;
        g *= r;
        r *= q;
        if k == k_lo { break; }
        k -= 1;
    }
}

fn cwt_r4_ifft(sre: &[f64], sim: &[f64], br: &[usize], wre: &[f64], wim: &[f64], re: &mut [f64], im: &mut [f64]) {
    let n = re.len();
    let half = n >> 1; let q4 = n >> 2;
    {
        let (r0, x0, r1, x1, r2, x2) = (sre[0], sim[0], sre[q4], sim[q4], sre[half], sim[half]);
        let (t0r, t0i, t1r, t1i) = (r0 + r2, x0 + x2, r0 - r2, x0 - x2);
        re[0] = t0r + r1; re[1] = t1r - x1; re[2] = t0r - r1; re[3] = t1r + x1;
        im[0] = t0i + x1; im[1] = t1i + r1; im[2] = t0i - x1; im[3] = t1i - r1;
    }
    let mut i = 4;
    while i < n {
        let (b0, b1) = (br[i], br[i + 2]);
        let (r0, x0, r1, x1) = (sre[b0], sim[b0], sre[b1], sim[b1]);
        re[i] = r0 + r1; re[i + 1] = r0 - x1; re[i + 2] = r0 - r1; re[i + 3] = r0 + x1;
        im[i] = x0 + x1; im[i + 1] = x0 + r1; im[i + 2] = x0 - x1; im[i + 3] = x0 - r1;
        i += 4;
    }
    let mut q = 4; let mut step = n >> 4;
    while q < n {
        let q4s = q << 2;
        let mut base = 0;
        while base < n {
            let (i1, i2, i3) = (base + q, base + 2 * q, base + 3 * q);
            let (a0r, a0i, a1r, a1i) = (re[base], im[base], re[i2], im[i2]);
            let (a2r, a2i, a3r, a3i) = (re[i1], im[i1], re[i3], im[i3]);
            let (t0r, t0i, t1r, t1i) = (a0r + a2r, a0i + a2i, a0r - a2r, a0i - a2i);
            let (t2r, t2i, t3r, t3i) = (a1r + a3r, a1i + a3i, a1r - a3r, a1i - a3i);
            re[base] = t0r + t2r; re[i1] = t1r - t3i; re[i2] = t0r - t2r; re[i3] = t1r + t3i;
            im[base] = t0i + t2i; im[i1] = t1i + t3r; im[i2] = t0i - t2i; im[i3] = t1i - t3r;
            for j in 1..q {
                let (j0, j1, j2, j3) = (base + j, base + j + q, base + j + 2 * q, base + j + 3 * q);
                let k1 = j * step; let k2 = k1 << 1; let k3 = k2 + k1;
                let (w1r, w1i, w2r, w2i, w3r, w3i) = (wre[k1], wim[k1], wre[k2], wim[k2], wre[k3], wim[k3]);
                let (b0r, b0i, x1r, x1i) = (re[j0], im[j0], re[j2], im[j2]);
                let (x2r, x2i, x3r, x3i) = (re[j1], im[j1], re[j3], im[j3]);
                let (b1r, b1i) = (x1r * w1r - x1i * w1i, x1r * w1i + x1i * w1r);
                let (b2r, b2i) = (x2r * w2r - x2i * w2i, x2r * w2i + x2i * w2r);
                let (b3r, b3i) = (x3r * w3r - x3i * w3i, x3r * w3i + x3i * w3r);
                let (u0r, u0i, u1r, u1i) = (b0r + b2r, b0i + b2i, b0r - b2r, b0i - b2i);
                let (u2r, u2i, u3r, u3i) = (b1r + b3r, b1i + b3i, b1r - b3r, b1i - b3i);
                re[j0] = u0r + u2r; re[j1] = u1r - u3i; re[j2] = u0r - u2r; re[j3] = u1r + u3i;
                im[j0] = u0i + u2i; im[j1] = u1i + u3r; im[j2] = u0i - u2i; im[j3] = u1i - u3r;
            }
            base += q4s;
        }
        q <<= 2; step >>= 2;
    }
}

fn cwt_morlet_range(xre: &[f64], xim: &[f64], scales: &[f64], br: &[usize],
                    tw_re: &[f64], tw_im_inv: &[f64], n: usize, s0: usize, s1: usize, dst: &mut [f64]) {
    let half = n >> 1;
    let dw = 6.283185307179586 / (n as f64);
    let inv_n = 1.0 / (n as f64);
    let w0 = 6.0f64;
    let adm = (-0.5 * w0 * w0).exp();
    let norm0 = 1.8827925275534299f64;
    let mut psi = vec![0.0f64; half + 1];
    let mut sre = vec![0.0f64; half + 1];
    let mut sim = vec![0.0f64; half + 1];
    let mut wre = vec![0.0f64; n];
    let mut wim = vec![0.0f64; n];
    for (li, si) in (s0..s1).enumerate() {
        let a = scales[si];
        let step = a * dw;
        let cs = norm0 * a.sqrt() * inv_n;
        let k_lo_m = if w0 > 9.5 { ((w0 - 9.5) / step) as usize } else { 1 }.max(1);
        let k_hi_m = (((w0 + 9.5) / step) as usize + 1).min(half);
        let k_hi_a = ((9.5 / step) as usize + 1).min(half);
        let k_hi = k_hi_m.max(k_hi_a);
        let k_lo = if k_hi_a > 0 { 1 } else { k_lo_m };
        let k_pk = ((w0 / step) as usize).max(k_lo_m).min(k_hi_m);
        let s2 = step * step;
        let q = if s2 < 90.0 { (-s2).exp() } else { 0.0 };
        psi[..=k_hi].fill(0.0);
        if k_lo_m <= k_hi_m {
            gauss_band_fwd(&mut psi, k_pk, k_hi_m, step, w0, cs, q);
            if k_pk > k_lo_m { gauss_band_bwd(&mut psi, k_pk - 1, k_lo_m, step, w0, cs, q); }
        }
        if k_hi_a > 0 { gauss_band_fwd(&mut psi, 1, k_hi_a, step, 0.0, -cs * adm, q); }
        sre.fill(0.0); sim.fill(0.0);
        for k in k_lo..=k_hi { let p = psi[k]; sre[k] = xre[k] * p; sim[k] = xim[k] * p; }
        cwt_r4_ifft(&sre, &sim, br, tw_re, tw_im_inv, &mut wre, &mut wim);
        let row = &mut dst[li * n..(li + 1) * n];
        for k in 0..n { row[k] = wre[k] + 0.5 * wim[k]; }
    }
}

fn run_cwt_morlet(x: &[f64], scales: &[f64], nt: usize) -> Vec<f64> {
    let n = x.len();
    let ns = scales.len();
    let mut tw_re = vec![0.0f64; n];
    let mut tw_im_inv = vec![0.0f64; n];
    for k in 0..n {
        let ang = 6.283185307179586 * (k as f64) / (n as f64);
        tw_re[k] = ang.cos(); tw_im_inv[k] = ang.sin();
    }
    let logn = n.trailing_zeros() as usize;
    let mut br = vec![0usize; n];
    for i in 0..n {
        let mut r = 0usize; let mut x0 = i;
        for _ in 0..logn { r = (r << 1) | (x0 & 1); x0 >>= 1; }
        br[i] = r;
    }
    let mut xre = x.to_vec();
    let mut xim = vec![0.0f64; n];
    fft_radix2_fwd(&mut xre, &mut xim, &tw_re, &tw_im_inv);
    let mut out = vec![0.0f64; ns * n];
    if nt <= 1 {
        cwt_morlet_range(&xre, &xim, scales, &br, &tw_re, &tw_im_inv, n, 0, ns, &mut out);
    } else {
        let per = (ns + nt - 1) / nt;
        thread::scope(|sc| {
            for (ti, chunk) in out.chunks_mut(per * n).enumerate() {
                let s0 = ti * per;
                let s1 = (s0 + chunk.len() / n).min(ns);
                let (xr, xi, scs, brv, tr, tiv) = (&xre[..], &xim[..], scales, &br[..], &tw_re[..], &tw_im_inv[..]);
                sc.spawn(move || cwt_morlet_range(xr, xi, scs, brv, tr, tiv, n, s0, s1, chunk));
            }
        });
    }
    out
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 4 { std::process::exit(2); }
    let wl = args[1].as_str();
    let dir = args[2].as_str();
    let reps: usize = args[3].parse::<usize>().unwrap_or(1).max(1);
    let mut times = Vec::with_capacity(reps);
    let out: Vec<f64> = match wl {
        "dwt1d" => {
            let x = read_bin(dir, "x1d.bin");
            let mut y = run_dwt1d(&x);
            for _ in 0..reps { let t0 = Instant::now(); y = run_dwt1d(&x); times.push(t0.elapsed().as_secs_f64() * 1000.0); }
            y
        }
        "cdf97_2d" | "cdf97_2d_8c" => {
            let img = read_bin(dir, "img2d.bin");
            let nt = if wl == "cdf97_2d_8c" { 8 } else { 1 };
            let mut y = run_cdf97_2d(&img, 1024, 1024, 4, nt);
            for _ in 0..reps { let t0 = Instant::now(); y = run_cdf97_2d(&img, 1024, 1024, 4, nt); times.push(t0.elapsed().as_secs_f64() * 1000.0); }
            y
        }
        "cwt_morlet" | "cwt_morlet_8c" => {
            let x = read_bin(dir, "xcwt.bin");
            let sc = read_bin(dir, "scales.bin");
            let nt = if wl == "cwt_morlet_8c" { 8 } else { 1 };
            let mut y = run_cwt_morlet(&x, &sc, nt);
            for _ in 0..reps { let t0 = Instant::now(); y = run_cwt_morlet(&x, &sc, nt); times.push(t0.elapsed().as_secs_f64() * 1000.0); }
            y
        }
        _ => std::process::exit(2),
    };
    times.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let med = times[reps / 2];
    write_bin(dir, wl, &out);
    println!("RESULT {} {:.6} {}", wl, med, qcheck(&out));
}
