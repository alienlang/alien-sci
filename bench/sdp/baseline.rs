// Rust arm for the 6-language SDP benchmark (identical contiguous algorithms).
use std::env;
use std::time::Instant;

const SDP_EPS: f64 = 2.220446049250313e-16;
const SQRT2: f64 = 1.4142135623730951;
const INV_SQRT2: f64 = 0.7071067811865475;

#[inline]
fn mix_val(h: i64, x: f64, scale: f64) -> i64 {
    let v = scale * x;
    let q = (v + if v < 0.0 { -0.5 } else { 0.5 }) as i64;
    (h.wrapping_mul(65599).wrapping_add(q)) & 2147483647
}

#[inline]
fn dot_n(a: &[f64], b: &[f64]) -> f64 {
    let mut s = 0.0;
    for i in 0..a.len() {
        s += a[i] * b[i];
    }
    s
}

#[inline]
fn norm2_n(a: &[f64]) -> f64 {
    dot_n(a, a).sqrt()
}

#[inline]
fn norm_inf_n(a: &[f64]) -> f64 {
    let mut m = 0.0f64;
    for &x in a {
        let v = x.abs();
        if v > m {
            m = v;
        }
    }
    m
}

#[inline]
fn hypot_safe(a: f64, b: f64) -> f64 {
    let aa = a.abs();
    let bb = b.abs();
    let (hi, lo) = if aa > bb { (aa, bb) } else { (bb, aa) };
    if hi == 0.0 {
        0.0
    } else {
        let r = lo / hi;
        hi * (1.0 + r * r).sqrt()
    }
}

fn sym_mat(n: usize, seed: i64) -> Vec<f64> {
    let mut dst = vec![0.0; n * n];
    for i in 0..n {
        for j in i..n {
            let k = (i as i64) * 131 + (j as i64) * 17 + seed;
            let h = ((k ^ (k >> 7)).wrapping_mul(2654435761)) & 2147483647;
            let v = (h % 20001) as f64 / 10000.0 - 1.0;
            if i == j {
                dst[i * n + i] = 2.0 * v;
            } else {
                dst[i * n + j] = v;
                dst[j * n + i] = v;
            }
        }
    }
    dst
}

fn svec(mat: &[f64], n: usize) -> Vec<f64> {
    let mut out = vec![0.0; n * (n + 1) / 2];
    let mut k = 0;
    for i in 0..n {
        out[k] = mat[i * n + i];
        k += 1;
        for j in (i + 1)..n {
            out[k] = SQRT2 * 0.5 * (mat[i * n + j] + mat[j * n + i]);
            k += 1;
        }
    }
    out
}

fn smat(v: &[f64], out: &mut [f64], n: usize) {
    let mut k = 0;
    for i in 0..n {
        out[i * n + i] = v[k];
        k += 1;
        for j in (i + 1)..n {
            let val = INV_SQRT2 * v[k];
            k += 1;
            out[i * n + j] = val;
            out[j * n + i] = val;
        }
    }
}

fn sym_eig_qt(mat: &[f64], d: &mut [f64], qt: &mut [f64], n: usize) {
    let nn = n * n;
    let mut z = vec![0.0; nn];
    let mut e = vec![0.0; n];
    let mut hs = vec![0.0; n];
    for i in 0..n {
        z[i * n + i] = mat[i * n + i];
        for j in (i + 1)..n {
            let avg = 0.5 * (mat[i * n + j] + mat[j * n + i]);
            z[i * n + j] = avg;
            z[j * n + i] = avg;
        }
    }
    for i in (1..n).rev() {
        let l = i - 1;
        if l == 0 {
            e[1] = z[n];
            hs[1] = 0.0;
            continue;
        }
        let mut sc = 0.0;
        for k in 0..=l {
            sc += z[i * n + k].abs();
        }
        if !(sc > 1e-300) {
            e[i] = 0.0;
            hs[i] = 0.0;
            continue;
        }
        let mut h0 = 0.0;
        for k in 0..=l {
            let v = z[i * n + k] / sc;
            z[i * n + k] = v;
            h0 += v * v;
        }
        let f = z[i * n + l];
        let g = if f < 0.0 { h0.sqrt() } else { -h0.sqrt() };
        e[i] = sc * g;
        let h = h0 - f * g;
        z[i * n + l] = f - g;
        for k in 0..=l {
            e[k] = 0.0;
        }
        for j in 0..=l {
            let uj = z[i * n + j];
            let mut s = z[j * n + j] * uj;
            for k in 0..j {
                let ajk = z[j * n + k];
                s += ajk * z[i * n + k];
                e[k] += ajk * uj;
            }
            e[j] += s;
        }
        let inv_h = 1.0 / h;
        let mut fdot = 0.0;
        for k in 0..=l {
            e[k] *= inv_h;
            fdot += z[i * n + k] * e[k];
        }
        let hh = fdot / (2.0 * h);
        for k in 0..=l {
            e[k] -= hh * z[i * n + k];
        }
        for j in 0..=l {
            let fj = z[i * n + j];
            let gj = e[j];
            for k in 0..=j {
                z[j * n + k] -= fj * e[k] + gj * z[i * n + k];
            }
        }
        hs[i] = h;
    }
    for k in 0..n {
        d[k] = z[k * n + k];
    }
    for k in 0..(n - 1) {
        e[k] = e[k + 1];
    }
    e[n - 1] = 0.0;
    qt.fill(0.0);
    for i in 0..n {
        qt[i * n + i] = 1.0;
    }
    for i in 2..n {
        if hs[i] == 0.0 {
            continue;
        }
        let inv_h = 1.0 / hs[i];
        let ui = &z[(i * n)..(i * n + i)];
        for j in 0..i {
            let qj = &mut qt[(j * n)..(j * n + i)];
            let mut g = 0.0;
            for k in 0..i {
                g += qj[k] * ui[k];
            }
            let fac = g * inv_h;
            for k in 0..i {
                qj[k] -= fac * ui[k];
            }
        }
    }
    for l in 0..n {
        for _ in 0..80 {
            let mut m = l;
            while m < n - 1 {
                let dd = d[m].abs() + d[m + 1].abs();
                if e[m].abs() <= SDP_EPS * dd {
                    break;
                }
                m += 1;
            }
            if m == l {
                break;
            }
            let g0 = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let r0 = hypot_safe(g0, 1.0);
            let mut g = d[m] - d[l] + e[l] / (g0 + if g0 < 0.0 { -r0 } else { r0 });
            let mut s = 1.0;
            let mut c = 1.0;
            let mut p = 0.0;
            let mut broke = false;
            for i in (l..m).rev() {
                let f = s * e[i];
                let b = c * e[i];
                let r = hypot_safe(f, g);
                e[i + 1] = r;
                if r == 0.0 {
                    d[i + 1] -= p;
                    e[m] = 0.0;
                    broke = true;
                    break;
                }
                s = f / r;
                c = g / r;
                let g1 = d[i + 1] - p;
                let r2 = (d[i] - g1) * s + 2.0 * c * b;
                p = s * r2;
                d[i + 1] = g1 + p;
                g = c * r2 - b;
                let (left, right) = qt.split_at_mut((i + 1) * n);
                let qi = &mut left[(i * n)..((i + 1) * n)];
                let qi1 = &mut right[0..n];
                for k in 0..n {
                    let q0 = qi[k];
                    let q1 = qi1[k];
                    qi[k] = c * q0 - s * q1;
                    qi1[k] = s * q0 + c * q1;
                }
            }
            if !broke {
                d[l] -= p;
                e[l] = g;
                e[m] = 0.0;
            }
        }
    }
    for i in 0..(n - 1) {
        let mut best = i;
        for j in (i + 1)..n {
            if d[j] < d[best] {
                best = j;
            }
        }
        if best != i {
            d.swap(i, best);
            for k in 0..n {
                qt.swap(i * n + k, best * n + k);
            }
        }
    }
}

fn project_psd_mat(mat: &[f64], pos: &mut [f64], n: usize) {
    let mut d = vec![0.0; n];
    let mut qt = vec![0.0; n * n];
    sym_eig_qt(mat, &mut d, &mut qt, n);
    let npos = d.iter().filter(|&&v| v > 0.0).count();
    if npos == 0 {
        pos.fill(0.0);
    } else if npos == n {
        pos.copy_from_slice(mat);
    } else if npos * 2 <= n {
        pos.fill(0.0);
        for r in 0..n {
            if d[r] <= 0.0 {
                continue;
            }
            let qr = &qt[(r * n)..((r + 1) * n)];
            for i in 0..n {
                let w = d[r] * qr[i];
                for j in i..n {
                    pos[i * n + j] += w * qr[j];
                }
            }
        }
        for i in 0..n {
            for j in (i + 1)..n {
                pos[j * n + i] = pos[i * n + j];
            }
        }
    } else {
        pos.copy_from_slice(mat);
        for r in 0..n {
            if d[r] >= 0.0 {
                continue;
            }
            let lam = -d[r];
            let qr = &qt[(r * n)..((r + 1) * n)];
            for i in 0..n {
                let w = lam * qr[i];
                for j in i..n {
                    pos[i * n + j] += w * qr[j];
                }
            }
        }
        for i in 0..n {
            for j in (i + 1)..n {
                pos[j * n + i] = pos[i * n + j];
            }
        }
    }
}

fn project_psd_svec(
    v: &[f64],
    out: &mut [f64],
    n: usize,
    mat_buf: &mut [f64],
    d_buf: &mut [f64],
    qt_buf: &mut [f64],
) {
    smat(v, mat_buf, n);
    sym_eig_qt(mat_buf, d_buf, qt_buf, n);
    let npos = d_buf.iter().filter(|&&x| x > 0.0).count();
    if npos == 0 {
        out.fill(0.0);
    } else if npos == n {
        out.copy_from_slice(v);
    } else if npos * 2 <= n {
        out.fill(0.0);
        for r in 0..n {
            if d_buf[r] <= 0.0 {
                continue;
            }
            let qr = &qt_buf[(r * n)..((r + 1) * n)];
            let mut k = 0;
            for i in 0..n {
                let w = d_buf[r] * qr[i];
                let w2 = SQRT2 * w;
                out[k] += w * qr[i];
                k += 1;
                for j in (i + 1)..n {
                    out[k] += w2 * qr[j];
                    k += 1;
                }
            }
        }
    } else {
        out.copy_from_slice(v);
        for r in 0..n {
            if d_buf[r] >= 0.0 {
                continue;
            }
            let lam = -d_buf[r];
            let qr = &qt_buf[(r * n)..((r + 1) * n)];
            let mut k = 0;
            for i in 0..n {
                let w = lam * qr[i];
                let w2 = SQRT2 * w;
                out[k] += w * qr[i];
                k += 1;
                for j in (i + 1)..n {
                    out[k] += w2 * qr[j];
                    k += 1;
                }
            }
        }
    }
}

fn chol_factor(a: &[f64], l: &mut [f64], n: usize) -> bool {
    l.fill(0.0);
    for i in 0..n {
        for j in 0..i {
            let mut s = a[i * n + j];
            for k in 0..j {
                s -= l[i * n + k] * l[j * n + k];
            }
            l[i * n + j] = s / l[j * n + j];
        }
        let mut d = a[i * n + i];
        for k in 0..i {
            d -= l[i * n + k] * l[i * n + k];
        }
        if !(d > 0.0) {
            return false;
        }
        l[i * n + i] = d.sqrt();
    }
    true
}

fn chol_solve(l: &[f64], rhs: &[f64], x: &mut [f64], n: usize) {
    x.copy_from_slice(rhs);
    for i in 0..n {
        let mut s = x[i];
        for k in 0..i {
            s -= l[i * n + k] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for k in (i + 1)..n {
            s -= l[k * n + i] * x[k];
        }
        x[i] = s / l[i * n + i];
    }
}

fn chol_inv(l: &[f64], inv: &mut [f64], n: usize) {
    let mut ej = vec![0.0; n];
    let mut col = vec![0.0; n];
    for j in 0..n {
        ej.fill(0.0);
        ej[j] = 1.0;
        chol_solve(l, &ej, &mut col, n);
        for i in 0..n {
            inv[i * n + j] = col[i];
        }
    }
}

fn solve_l_mat(l: &[f64], b: &[f64], y: &mut [f64], n: usize) {
    y.copy_from_slice(b);
    for i in 0..n {
        for k in 0..i {
            let lik = l[i * n + k];
            if lik == 0.0 {
                continue;
            }
            for j in 0..n {
                y[i * n + j] -= lik * y[k * n + j];
            }
        }
        let invd = 1.0 / l[i * n + i];
        for j in 0..n {
            y[i * n + j] *= invd;
        }
    }
}

fn step_max_cong(l: &[f64], dm: &[f64], n: usize) -> f64 {
    let nn = n * n;
    let mut y = vec![0.0; nn];
    let mut yt = vec![0.0; nn];
    let mut g = vec![0.0; nn];
    let mut d = vec![0.0; n];
    let mut qt = vec![0.0; nn];
    solve_l_mat(l, dm, &mut y, n);
    for i in 0..n {
        for j in 0..n {
            yt[j * n + i] = y[i * n + j];
        }
    }
    solve_l_mat(l, &yt, &mut g, n);
    sym_eig_qt(&g, &mut d, &mut qt, n);
    if d[0] < 0.0 {
        (-1.0 / d[0]).min(1.0)
    } else {
        1.0
    }
}

fn matmul_sym_r(a: &[f64], bsym: &[f64], dst: &mut [f64], n: usize) {
    for i in 0..n {
        let ai = &a[(i * n)..((i + 1) * n)];
        for j in 0..n {
            dst[i * n + j] = dot_n(ai, &bsym[(j * n)..((j + 1) * n)]);
        }
    }
}

struct AdmmProb {
    n: usize,
    m: usize,
    p: usize,
    rptr: Vec<usize>,
    cols: Vec<usize>,
    vals: Vec<f64>,
    c_sv: Vec<f64>,
    b_vec: Vec<f64>,
}

fn run_admm48(pr: &AdmmProb) -> i64 {
    let (n, m, p, nnz) = (pr.n, pr.m, pr.p, pr.vals.len());
    let mut a_eq = pr.vals.clone();
    let mut d_row = vec![1.0; m];
    let mut e_cone = 1.0;
    for _ in 0..5 {
        for i in 0..m {
            let mut ss = 0.0;
            for k in pr.rptr[i]..pr.rptr[i + 1] {
                ss += a_eq[k] * a_eq[k];
            }
            let rn = ss.sqrt();
            if rn > 1e-8 {
                let sc = (1.0 / rn.sqrt()).clamp(1e-4, 1e4);
                for k in pr.rptr[i]..pr.rptr[i + 1] {
                    a_eq[k] *= sc;
                }
                d_row[i] *= sc;
            }
        }
        let crms = norm2_n(&a_eq) / (p as f64).sqrt();
        if crms > 1e-8 {
            let es = (1.0 / crms.sqrt()).clamp(1e-4, 1e4);
            for k in 0..nnz {
                a_eq[k] *= es;
            }
            e_cone *= es;
        }
    }
    let mut b_eq: Vec<f64> = (0..m).map(|i| d_row[i] * pr.b_vec[i]).collect();
    let nb = norm2_n(&b_eq);
    let sig_b = if nb > 1e-8 { (1.0 / nb).clamp(1e-4, 1e4) } else { 1.0 };
    for v in &mut b_eq {
        *v *= sig_b;
    }
    let mut c_eq: Vec<f64> = pr.c_sv.iter().map(|&v| v * e_cone).collect();
    let nc = norm2_n(&c_eq);
    let sig_c = if nc > 1e-8 { (1.0 / nc).clamp(1e-4, 1e4) } else { 1.0 };
    for v in &mut c_eq {
        *v *= sig_c;
    }

    let mut kmat = vec![0.0; m * m];
    for i in 0..m {
        for j in i..m {
            let (mut ka, ha) = (pr.rptr[i], pr.rptr[i + 1]);
            let (mut kb, hb) = (pr.rptr[j], pr.rptr[j + 1]);
            let mut s = 0.0;
            while ka < ha && kb < hb {
                let (ca, cb) = (pr.cols[ka], pr.cols[kb]);
                if ca == cb {
                    s += a_eq[ka] * a_eq[kb];
                    ka += 1;
                    kb += 1;
                } else if ca < cb {
                    ka += 1;
                } else {
                    kb += 1;
                }
            }
            if i == j {
                kmat[i * m + i] = 1.0 + s;
            } else {
                kmat[i * m + j] = s;
                kmat[j * m + i] = s;
            }
        }
    }
    let mut lk = vec![0.0; m * m];
    chol_factor(&kmat, &mut lk, m);

    let mut gy = vec![0.0; m];
    let mut gx = c_eq.clone();
    let mut rhs_y = vec![0.0; m];
    for i in 0..m {
        let mut d = 0.0;
        for k in pr.rptr[i]..pr.rptr[i + 1] {
            d += a_eq[k] * c_eq[pr.cols[k]];
        }
        rhs_y[i] = -b_eq[i] - d;
    }
    chol_solve(&lk, &rhs_y, &mut gy, m);
    for i in 0..m {
        let yi = gy[i];
        for k in pr.rptr[i]..pr.rptr[i + 1] {
            gx[pr.cols[k]] += yi * a_eq[k];
        }
    }
    let gam = 1.0 - dot_n(&b_eq, &gy) + dot_n(&c_eq, &gx);
    let bnorm = norm_inf_n(&pr.b_vec);
    let cnorm = norm2_n(&pr.c_sv);

    let nv = m + p + 1;
    let mut z = vec![0.0; nv];
    z[m + p] = 1.0;
    let mut z_prev = z.clone();
    let mut g_prev = vec![0.0; nv];
    let mut tz_safe = z.clone();
    let mut gn_safe = 1.0;
    let mut tz = vec![0.0; nv];
    let mut g = vec![0.0; nv];
    let mut x = vec![0.0; p];
    let mut s = vec![0.0; p];
    let mut wx = vec![0.0; p];
    let mut qy = vec![0.0; m];
    let mut qx = vec![0.0; p];
    let mut mat_buf = vec![0.0; n * n];
    let mut d_buf = vec![0.0; n];
    let mut qt_buf = vec![0.0; n * n];
    let mut dz_h: Vec<Vec<f64>> = Vec::with_capacity(8);
    let mut dg_h: Vec<Vec<f64>> = Vec::with_capacity(8);
    let mut tried_aa = false;
    let mut it = 0usize;

    while it <= 5000 {
        let y = &z[0..m];
        let zx = &z[m..(m + p)];
        let zt = z[m + p];
        project_psd_svec(zx, &mut x, n, &mut mat_buf, &mut d_buf, &mut qt_buf);
        for i in 0..p {
            s[i] = x[i] - zx[i];
            wx[i] = x[i] + s[i];
        }
        let tau = zt.max(0.0);
        let kap = tau - zt;
        for i in 0..m {
            let mut d = 0.0;
            for k in pr.rptr[i]..pr.rptr[i + 1] {
                d += a_eq[k] * wx[pr.cols[k]];
            }
            rhs_y[i] = y[i] - d;
        }
        chol_solve(&lk, &rhs_y, &mut qy, m);
        qx.copy_from_slice(&wx);
        for i in 0..m {
            let yi = qy[i];
            for k in pr.rptr[i]..pr.rptr[i + 1] {
                qx[pr.cols[k]] += yi * a_eq[k];
            }
        }
        let tt = (tau + kap - dot_n(&b_eq, &qy) + dot_n(&c_eq, &qx)) / gam;
        for i in 0..m {
            tz[i] = 1.5 * (qy[i] - tt * gy[i]) - 0.5 * y[i];
        }
        for i in 0..p {
            tz[m + i] = zx[i] + 1.5 * ((qx[i] - tt * gx[i]) - x[i]);
        }
        tz[m + p] = zt + 1.5 * (tt - tau);
        for i in 0..nv {
            g[i] = tz[i] - z[i];
        }
        let gn = norm2_n(&g);
        if tried_aa && gn > 1.2 * gn_safe {
            z.copy_from_slice(&tz_safe);
            dz_h.clear();
            dg_h.clear();
            tried_aa = false;
            continue;
        }
        if it == 5000 || (it > 0 && it % 25 == 0) {
            if tau > 1e-6 * kap.max(1.0) {
                let sx = e_cone / (sig_b * tau);
                let sy = 1.0 / (sig_c * tau);
                let ss = 1.0 / (sig_c * e_cone * tau);
                let mut rp_max = 0.0f64;
                for i in 0..m {
                    let mut d = 0.0;
                    for k in pr.rptr[i]..pr.rptr[i + 1] {
                        d += pr.vals[k] * (x[pr.cols[k]] * sx);
                    }
                    rp_max = rp_max.max((d - pr.b_vec[i]).abs());
                }
                for i in 0..p {
                    qx[i] = s[i] * ss - pr.c_sv[i];
                }
                for i in 0..m {
                    let yi = d_row[i] * y[i] * sy;
                    for k in pr.rptr[i]..pr.rptr[i + 1] {
                        qx[pr.cols[k]] += yi * pr.vals[k];
                    }
                }
                let rel_p = rp_max / (1.0 + bnorm);
                let rel_d = norm2_n(&qx) / (1.0 + cnorm);
                let pobj = dot_n(&pr.c_sv, &x) * sx;
                let mut dobj = 0.0;
                let mut ysum = 0.0;
                for i in 0..m {
                    let yi = d_row[i] * y[i] * sy;
                    dobj += pr.b_vec[i] * yi;
                    ysum += yi;
                }
                let rel_g = (pobj - dobj).abs() / (1.0 + pobj.abs() + dobj.abs());
                if rel_p <= 1e-6 && rel_d <= 1e-6 && rel_g <= 1e-6 {
                    let mut tr_x = 0.0;
                    let mut idx = 0;
                    for i in 0..n {
                        tr_x += x[idx] * sx;
                        idx += n - i;
                    }
                    let h = mix_val(19, pobj, 1e3);
                    let h = mix_val(h, dobj, 1e3);
                    let h = mix_val(h, tr_x, 1e3);
                    return mix_val(h, ysum, 1e3);
                }
            }
        }
        if it > 0 {
            let dz: Vec<f64> = (0..nv).map(|i| z[i] - z_prev[i]).collect();
            let dg: Vec<f64> = (0..nv).map(|i| g[i] - g_prev[i]).collect();
            dz_h.insert(0, dz);
            dg_h.insert(0, dg);
            if dz_h.len() > 8 {
                dz_h.pop();
                dg_h.pop();
            }
        }
        z_prev.copy_from_slice(&z);
        g_prev.copy_from_slice(&g);
        tz_safe.copy_from_slice(&tz);
        gn_safe = gn;
        tried_aa = false;
        let hk = dg_h.len();
        if hk > 0 {
            let mut gm = vec![0.0; hk * hk];
            let mut gl = vec![0.0; hk * hk];
            let mut rhs_aa = vec![0.0; hk];
            let mut gam_aa = vec![0.0; hk];
            let mut tr = 0.0;
            for i in 0..hk {
                rhs_aa[i] = dot_n(&dg_h[i], &g);
                for j in i..hk {
                    let d = dot_n(&dg_h[i], &dg_h[j]);
                    gm[i * hk + j] = d;
                    gm[j * hk + i] = d;
                }
                tr += gm[i * hk + i];
            }
            let reg = 1e-12 * (tr + 1e-16);
            for i in 0..hk {
                gm[i * hk + i] += reg;
            }
            if chol_factor(&gm, &mut gl, hk) {
                chol_solve(&gl, &rhs_aa, &mut gam_aa, hk);
                z.copy_from_slice(&tz);
                for j in 0..hk {
                    let gj = gam_aa[j];
                    for i in 0..nv {
                        z[i] -= gj * (dz_h[j][i] + dg_h[j][i]);
                    }
                }
                tried_aa = true;
            } else {
                z.copy_from_slice(&tz);
                dz_h.clear();
                dg_h.clear();
            }
        } else {
            z.copy_from_slice(&tz);
        }
        let unorm = norm2_n(&z);
        if unorm > 1e3 || (unorm > 0.0 && unorm < 1e-3) {
            let sc_u = 10.0 / unorm;
            for i in 0..nv {
                z[i] *= sc_u;
                z_prev[i] *= sc_u;
                g_prev[i] *= sc_u;
                tz_safe[i] *= sc_u;
            }
            gn_safe *= sc_u;
            for j in 0..dz_h.len() {
                for i in 0..nv {
                    dz_h[j][i] *= sc_u;
                    dg_h[j][i] *= sc_u;
                }
            }
        }
        it += 1;
    }
    0
}

fn run_ipm20(c_mat: &[f64], amats: &[f64], b_vec: &[f64], n: usize, m: usize) -> i64 {
    let nn = n * n;
    let bnorm = norm_inf_n(b_vec);
    let cnorm = norm2_n(c_mat);
    let mut amax = 0.0f64;
    let mut bp0 = 1.0f64;
    for i in 0..m {
        let an = norm2_n(&amats[(i * nn)..((i + 1) * nn)]);
        amax = amax.max(an);
        bp0 = bp0.max((1.0 + b_vec[i].abs()) / (1.0 + an));
    }
    let bp = ((n as f64).sqrt() * bp0).max(1.0);
    let bd = cnorm.max(amax).max(1.0);
    let mut x = vec![0.0; nn];
    let mut s = vec![0.0; nn];
    let mut y = vec![0.0; m];
    for i in 0..n {
        x[i * n + i] = bp;
        s[i * n + i] = bd;
    }

    let mut rp = vec![0.0; m];
    let mut rd = vec![0.0; nn];
    let mut lx = vec![0.0; nn];
    let mut lxt = vec![0.0; nn];
    let mut ls = vec![0.0; nn];
    let mut sinv = vec![0.0; nn];
    let mut bmats = vec![0.0; m * nn];
    let mut tj = vec![0.0; nn];
    let mut mmat = vec![0.0; m * m];
    let mut lm = vec![0.0; m * m];
    let mut xrd = vec![0.0; nn];
    let mut tmp = vec![0.0; nn];
    let mut wbuf = vec![0.0; nn];
    let mut hvec = vec![0.0; m];
    let mut dy_a = vec![0.0; m];
    let mut ds_a = vec![0.0; nn];
    let mut dx_a = vec![0.0; nn];
    let mut dxds = vec![0.0; nn];
    let mut dy = vec![0.0; m];
    let mut ds = vec![0.0; nn];
    let mut dx = vec![0.0; nn];

    for _ in 0..=80 {
        for i in 0..m {
            rp[i] = b_vec[i] - dot_n(&amats[(i * nn)..((i + 1) * nn)], &x);
        }
        for k in 0..nn {
            rd[k] = c_mat[k] - s[k];
        }
        for i in 0..m {
            let yi = y[i];
            if yi == 0.0 {
                continue;
            }
            let ai = &amats[(i * nn)..((i + 1) * nn)];
            for k in 0..nn {
                rd[k] -= yi * ai[k];
            }
        }
        let pobj = dot_n(c_mat, &x);
        let dobj = dot_n(b_vec, &y);
        let comp = dot_n(&x, &s);
        let mu = comp.max(0.0) / (n as f64);
        let rel_p = norm_inf_n(&rp) / (1.0 + bnorm);
        let rel_d = norm2_n(&rd) / (1.0 + cnorm);
        let obj_sc = (0.05 * (pobj.abs() + dobj.abs())).max(1.0);
        let rel_g = (pobj - dobj).abs() / obj_sc;
        let rel_c = comp.abs() / obj_sc;
        if rel_p <= 1e-10 && rel_d <= 1e-10 && rel_g <= 1e-10 && rel_c <= 2e-10 {
            let mut h = mix_val(19, pobj, 1e8);
            h = mix_val(h, dobj, 1e8);
            for i in 0..m {
                h = mix_val(h, y[i], 1e4);
            }
            for i in 0..n {
                h = mix_val(h, x[i * n + i], 1e4);
            }
            return h;
        }
        chol_factor(&x, &mut lx, n);
        chol_factor(&s, &mut ls, n);
        chol_inv(&ls, &mut sinv, n);
        for i in 0..n {
            for j in 0..n {
                lxt[j * n + i] = lx[i * n + j];
            }
        }
        for j in 0..m {
            solve_l_mat(&ls, &amats[(j * nn)..((j + 1) * nn)], &mut tj, n);
            let bj = &mut bmats[(j * nn)..((j + 1) * nn)];
            for r in 0..n {
                for c in 0..n {
                    let mut acc = 0.0;
                    for k in c..n {
                        acc += tj[r * n + k] * lxt[c * n + k];
                    }
                    bj[r * n + c] = acc;
                }
            }
        }
        for i in 0..m {
            for j in i..m {
                let d = dot_n(&bmats[(i * nn)..((i + 1) * nn)], &bmats[(j * nn)..((j + 1) * nn)]);
                mmat[i * m + j] = d;
                mmat[j * m + i] = d;
            }
        }
        chol_factor(&mmat, &mut lm, m);

        matmul_sym_r(&x, &rd, &mut xrd, n);
        matmul_sym_r(&xrd, &sinv, &mut tmp, n);
        for k in 0..nn {
            wbuf[k] = -x[k] - tmp[k];
        }
        for i in 0..m {
            hvec[i] = rp[i] - dot_n(&amats[(i * nn)..((i + 1) * nn)], &wbuf);
        }
        chol_solve(&lm, &hvec, &mut dy_a, m);
        ds_a.copy_from_slice(&rd);
        for i in 0..m {
            let ai = &amats[(i * nn)..((i + 1) * nn)];
            let yi = dy_a[i];
            for k in 0..nn {
                ds_a[k] -= yi * ai[k];
            }
        }
        matmul_sym_r(&x, &ds_a, &mut wbuf, n);
        matmul_sym_r(&wbuf, &sinv, &mut tmp, n);
        for k in 0..nn {
            wbuf[k] = -x[k] - tmp[k];
        }
        for i in 0..n {
            dx_a[i * n + i] = wbuf[i * n + i];
            for j in (i + 1)..n {
                let avg = 0.5 * (wbuf[i * n + j] + wbuf[j * n + i]);
                dx_a[i * n + j] = avg;
                dx_a[j * n + i] = avg;
            }
        }
        let ap_a = step_max_cong(&lx, &dx_a, n);
        let ad_a = step_max_cong(&ls, &ds_a, n);
        let mut mu_a = 0.0;
        for k in 0..nn {
            mu_a += (x[k] + ap_a * dx_a[k]) * (s[k] + ad_a * ds_a[k]);
        }
        mu_a = mu_a.max(0.0) / (n as f64);
        let rat = if mu > 0.0 { (mu_a / mu).min(1.0) } else { 0.0 };
        let sig0 = (rat * rat * rat).min(0.8);
        let amin = ap_a.min(ad_a);
        let sigma = if amin < 0.1 { sig0.max(0.25) } else { sig0 };
        let eta = if amin < 0.1 { ap_a * ad_a } else { 1.0 };

        matmul_sym_r(&dx_a, &ds_a, &mut dxds, n);
        for k in 0..nn {
            wbuf[k] = xrd[k] + eta * dxds[k];
        }
        matmul_sym_r(&wbuf, &sinv, &mut tmp, n);
        let smu = sigma * mu;
        for k in 0..nn {
            wbuf[k] = smu * sinv[k] - x[k] - tmp[k];
        }
        for i in 0..m {
            hvec[i] = rp[i] - dot_n(&amats[(i * nn)..((i + 1) * nn)], &wbuf);
        }
        chol_solve(&lm, &hvec, &mut dy, m);
        ds.copy_from_slice(&rd);
        for i in 0..m {
            let ai = &amats[(i * nn)..((i + 1) * nn)];
            let yi = dy[i];
            for k in 0..nn {
                ds[k] -= yi * ai[k];
            }
        }
        matmul_sym_r(&x, &ds, &mut wbuf, n);
        for k in 0..nn {
            wbuf[k] += eta * dxds[k];
        }
        matmul_sym_r(&wbuf, &sinv, &mut tmp, n);
        for k in 0..nn {
            wbuf[k] = smu * sinv[k] - x[k] - tmp[k];
        }
        for i in 0..n {
            dx[i * n + i] = wbuf[i * n + i];
            for j in (i + 1)..n {
                let avg = 0.5 * (wbuf[i * n + j] + wbuf[j * n + i]);
                dx[i * n + j] = avg;
                dx[j * n + i] = avg;
            }
        }
        let ap_m = step_max_cong(&lx, &dx, n);
        let ad_m = step_max_cong(&ls, &ds, n);
        let gam = if ap_m.min(ad_m) > 0.5 { 0.99 } else { 0.98 };
        let ap = (gam * ap_m).min(1.0);
        let ad = (gam * ad_m).min(1.0);
        for k in 0..nn {
            x[k] += ap * dx[k];
            s[k] += ad * ds[k];
        }
        for i in 0..m {
            y[i] += ad * dy[i];
        }
    }
    0
}

fn run_psd_batch(mats: &[f64], cnt: usize, n: usize) -> i64 {
    let nn = n * n;
    let mut pos = vec![0.0; nn];
    let mut h = 19i64;
    for b in 0..cnt {
        project_psd_mat(&mats[(b * nn)..((b + 1) * nn)], &mut pos, n);
        let mut tr = 0.0;
        for i in 0..n {
            tr += pos[i * n + i];
        }
        let fnrm = norm2_n(&pos);
        h = mix_val(mix_val(h, tr, 1e6), fnrm, 1e6);
    }
    h
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 4 {
        std::process::exit(2);
    }
    let job = args[1].as_str();
    let reps: usize = args[2].parse().unwrap_or(0);
    let warm: usize = args[3].parse().unwrap_or(0);
    if reps == 0 {
        std::process::exit(2);
    }

    let n48 = 48usize;
    let mut c48 = vec![0.0; n48 * n48];
    for i in 0..n48 {
        let v1 = (i + 1) % n48;
        let v2 = (i + 3) % n48;
        let mut v3 = (i * 7 + 17) % n48;
        if v3 == i {
            v3 = (i + 2) % n48;
        }
        let ws = [
            1.0 + 0.25 * ((i + 17) % 5) as f64,
            0.5 + 0.3 * ((i * 3 + 1) % 7) as f64,
            0.75 + 0.2 * ((i * 5 + 2) % 6) as f64,
        ];
        let vs = [v1, v2, v3];
        for e in 0..3 {
            let q = 0.25 * ws[e];
            let v = vs[e];
            c48[i * n48 + i] -= q;
            c48[v * n48 + v] -= q;
            c48[i * n48 + v] += q;
            c48[v * n48 + i] += q;
        }
    }
    let mut rptr = Vec::with_capacity(n48 + 1);
    let mut cols = Vec::with_capacity(n48);
    let mut diag_k = 0usize;
    for i in 0..n48 {
        rptr.push(i);
        cols.push(diag_k);
        diag_k += n48 - i;
    }
    rptr.push(n48);
    let pr48 = AdmmProb {
        n: n48,
        m: n48,
        p: n48 * (n48 + 1) / 2,
        rptr,
        cols,
        vals: vec![1.0; n48],
        c_sv: svec(&c48, n48),
        b_vec: vec![1.0; n48],
    };

    let (n20, m24, nn20) = (20usize, 24usize, 400usize);
    let mut a24 = Vec::with_capacity(m24 * nn20);
    for i in 0..m24 {
        a24.extend_from_slice(&sym_mat(n20, 100 + (i as i64) * 37));
    }
    let mut xt = sym_mat(n20, 7);
    let mut st = sym_mat(n20, 13);
    for k in 0..nn20 {
        xt[k] *= 0.05;
        st[k] *= 0.05;
    }
    for i in 0..n20 {
        xt[i * n20 + i] += 1.5;
        st[i * n20 + i] += 1.5;
    }
    let mut b24 = vec![0.0; m24];
    let mut c20 = st;
    for i in 0..m24 {
        let ai = &a24[(i * nn20)..((i + 1) * nn20)];
        b24[i] = dot_n(ai, &xt);
        let yi = ((i * 13 + 7) % 19) as f64 / 10.0 - 0.9;
        for k in 0..nn20 {
            c20[k] += yi * ai[k];
        }
    }

    let mut batch32 = Vec::with_capacity(200 * 1024);
    for i in 0..200 {
        batch32.extend_from_slice(&sym_mat(32, 500 + (i as i64) * 19));
    }

    let mut ck = 0i64;
    for _ in 0..warm {
        ck = match job {
            "admm_maxcut48" => run_admm48(&pr48),
            "ipm_dense20" => run_ipm20(&c20, &a24, &b24, n20, m24),
            "psd_proj32" => run_psd_batch(&batch32, 200, 32),
            _ => std::process::exit(2),
        };
    }
    let t0 = Instant::now();
    for _ in 0..reps {
        ck = match job {
            "admm_maxcut48" => run_admm48(&pr48),
            "ipm_dense20" => run_ipm20(&c20, &a24, &b24, n20, m24),
            "psd_proj32" => run_psd_batch(&batch32, 200, 32),
            _ => std::process::exit(2),
        };
    }
    let ms = t0.elapsed().as_secs_f64() * 1e3 / (reps as f64);
    println!("WORKLOAD {} MS {:.6} CHECKSUM {}", job, ms, ck);
}
