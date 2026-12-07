// Exact apples-to-apples Rust baseline for the six-language BVP collocation benchmark.
use std::env;
use std::time::Instant;

const PI_VAL: f64 = 3.141592653589793;
const FD_EPS: f64 = 1.4901161193847656e-8;
const LOB_T1: f64 = 0.17267316464601143;
const LOB_T3: f64 = 0.8273268353539886;

fn digest_vec(v: &[f64]) -> u32 {
    let mut h: u32 = 2166136261;
    for &val in v {
        let x = val * 1.0e5;
        let q: i64 = if x < 0.0 { (x - 0.5) as i64 } else { (x + 0.5) as i64 };
        let mut u = q as u64;
        for _ in 0..4 {
            h = (h ^ ((u & 0xff) as u32)).wrapping_mul(16777619);
            u >>= 8;
        }
    }
    h
}

fn lcg_next(s: i64) -> i64 {
    (s * 1664525 + 1013904223) % 2147483648
}

fn fill_rand(v: &mut [f64], mut s: i64) -> i64 {
    for x in v.iter_mut() {
        s = lcg_next(s);
        *x = ((s % 20001) as f64) / 10000.0 - 1.0;
    }
    s
}

fn pow2_inv_scale(amax: f64) -> f64 {
    if !(amax > 0.0) || !amax.is_finite() {
        return 0.0;
    }
    let bits = amax.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i32;
    let e = if exp == 0 {
        let scaled = amax * 1.8014398509481984e16;
        let sb = scaled.to_bits();
        let se = ((sb >> 52) & 0x7ff) as i32 - 1023 - 54;
        (-se).clamp(-1020, 1020)
    } else {
        (-(exp - 1023)).clamp(-1020, 1020)
    };
    f64::from_bits(((e + 1023) as u64) << 52)
}

struct AbdFactor {
    m: usize,
    n: usize,
    k: usize,
    u: Vec<f64>,
    l: Vec<f64>,
    fin: Vec<f64>,
    piv: Vec<usize>,
    d_row: Vec<f64>,
    d_col: Vec<f64>,
}

fn abd_factor(
    a: &[f64], b: &[f64], c: &[f64],
    ga: &[f64], gb: &[f64], gp: &[f64],
    m: usize, n: usize, k: usize,
) -> Option<AbdFactor> {
    let nk = n + k;
    let rp = n + nk;
    let cp = n + rp;
    let m1 = m - 1;
    let nvars = (m + 1) * n + k;
    let u_rows = if m == 1 { 0 } else { m1 * n + rp };
    let mut u = vec![0.0; u_rows * cp];
    let mut l = vec![0.0; m1 * n * nk];
    let mut fin = vec![0.0; rp * rp];
    let mut piv = vec![0usize; m1 * n + rp];
    let mut d_row = vec![0.0f64; nvars];
    let mut d_col = vec![0.0f64; nvars];
    let mut r_norm = vec![0.0f64; nvars];
    let mut rs = vec![0.0f64; rp];

    for blk in 0..m {
        for r in 0..n {
            let ab_off = blk * n * n + r * n;
            let c_off = blk * n * k + r * k;
            let mut s = 0.0f64;
            for j in 0..n { s = s.max(a[ab_off + j].abs()).max(b[ab_off + j].abs()); }
            for j in 0..k { s = s.max(c[c_off + j].abs()); }
            let dr = pow2_inv_scale(s);
            if dr == 0.0 { return None; }
            let idx = blk * n + r;
            d_row[idx] = dr;
            let rn = dr * s;
            r_norm[idx] = rn.min(1.0);
        }
    }
    for r in 0..nk {
        let mut s = 0.0f64;
        for j in 0..n { s = s.max(ga[r * n + j].abs()).max(gb[r * n + j].abs()); }
        for j in 0..k { s = s.max(gp[r * k + j].abs()); }
        let dr = pow2_inv_scale(s);
        if dr == 0.0 { return None; }
        let idx = m * n + r;
        d_row[idx] = dr;
        let rn = dr * s;
        r_norm[idx] = rn.min(1.0);
    }
    let p_col0 = (m + 1) * n;
    for blk in 0..m {
        let c0 = blk * n;
        for r in 0..n {
            let dr = d_row[c0 + r];
            let ab_off = blk * n * n + r * n;
            let c_off = blk * n * k + r * k;
            for j in 0..n {
                d_col[c0 + j] = d_col[c0 + j].max((dr * a[ab_off + j]).abs());
                d_col[c0 + n + j] = d_col[c0 + n + j].max((dr * b[ab_off + j]).abs());
            }
            for j in 0..k {
                d_col[p_col0 + j] = d_col[p_col0 + j].max((dr * c[c_off + j]).abs());
            }
        }
    }
    for r in 0..nk {
        let dr = d_row[m * n + r];
        for j in 0..n {
            d_col[j] = d_col[j].max((dr * ga[r * n + j]).abs());
            d_col[m * n + j] = d_col[m * n + j].max((dr * gb[r * n + j]).abs());
        }
        for j in 0..k {
            d_col[p_col0 + j] = d_col[p_col0 + j].max((dr * gp[r * k + j]).abs());
        }
    }
    for j in 0..nvars {
        let dc = pow2_inv_scale(d_col[j]);
        if dc == 0.0 { return None; }
        d_col[j] = dc;
    }

    rs[..nk].copy_from_slice(&r_norm[m * n..m * n + nk]);

    if m == 1 {
        for r in 0..nk {
            let dr = d_row[n + r];
            for j in 0..n {
                fin[r * rp + j] = (dr * ga[r * n + j]) * d_col[j];
                fin[r * rp + n + j] = (dr * gb[r * n + j]) * d_col[n + j];
            }
            for j in 0..k { fin[r * rp + 2 * n + j] = (dr * gp[r * k + j]) * d_col[2 * n + j]; }
        }
        for r in 0..n {
            let row = nk + r;
            let dr = d_row[r];
            for j in 0..n {
                fin[row * rp + j] = (dr * a[r * n + j]) * d_col[j];
                fin[row * rp + n + j] = (dr * b[r * n + j]) * d_col[n + j];
            }
            for j in 0..k { fin[row * rp + 2 * n + j] = (dr * c[r * k + j]) * d_col[2 * n + j]; }
            rs[row] = r_norm[r];
        }
    } else {
        for r in 0..nk {
            let dr = d_row[m * n + r];
            for j in 0..n {
                u[r * cp + j] = (dr * ga[r * n + j]) * d_col[j];
                u[r * cp + 2 * n + j] = (dr * gb[r * n + j]) * d_col[m * n + j];
            }
            for j in 0..k { u[r * cp + 3 * n + j] = (dr * gp[r * k + j]) * d_col[p_col0 + j]; }
        }
        for blk in 0..m1 {
            let base = blk * n;
            for r in 0..n {
                let row = base + nk + r;
                let ab_off = blk * n * n + r * n;
                let c_off = blk * n * k + r * k;
                let dr = d_row[base + r];
                for j in 0..n {
                    u[row * cp + j] = (dr * a[ab_off + j]) * d_col[base + j];
                    u[row * cp + n + j] = (dr * b[ab_off + j]) * d_col[base + n + j];
                }
                for j in 0..k { u[row * cp + 3 * n + j] = (dr * c[c_off + j]) * d_col[p_col0 + j]; }
                rs[nk + r] = r_norm[base + r];
            }
            for col in 0..n {
                let mut pr = col;
                let mut best = -1.0f64;
                for r in col..rp {
                    let v = u[(base + r) * cp + col].abs();
                    if v > best { best = v; pr = r; }
                }
                let pval = u[(base + pr) * cp + col];
                let pmag = pval.abs();
                let scale = rs[pr];
                if !pval.is_finite() || pmag == 0.0 || pmag <= 1.0e-14 * scale { return None; }
                if pr != col {
                    let oc = (base + col) * cp;
                    let op = (base + pr) * cp;
                    for j in col..cp { u.swap(oc + j, op + j); }
                    rs.swap(col, pr);
                }
                piv[base + col] = pr;
                let oc = (base + col) * cp;
                for r in (col + 1)..rp {
                    let oj = (base + r) * cp;
                    let a_jc = u[oj + col];
                    if a_jc == 0.0 { continue; }
                    let mult = a_jc / pval;
                    u[oj + col] = mult;
                    for j in (col + 1)..cp { let v = u[oc + j]; u[oj + j] -= mult * v; }
                }
            }
            for col in 0..n {
                let loff = (base + col) * nk;
                for s in 0..nk { l[loff + s] = u[(base + n + s) * cp + col]; }
            }
            for s in 0..nk { rs[s] = rs[n + s]; }
            if blk + 1 < m1 {
                let nb = (blk + 1) * n;
                for r in 0..nk {
                    let ro = (nb + r) * cp;
                    for j in 0..n { u[ro + j] = u[ro + n + j]; u[ro + n + j] = 0.0; }
                }
            }
        }
        let nb = m1 * n;
        for r in 0..nk {
            let uo = (nb + r) * cp + n;
            fin[r * rp..r * rp + rp].copy_from_slice(&u[uo..uo + rp]);
        }
        for r in 0..n {
            let ab_off = m1 * n * n + r * n;
            let c_off = m1 * n * k + r * k;
            let dr = d_row[nb + r];
            let fo = (nk + r) * rp;
            for j in 0..n {
                fin[fo + j] = (dr * a[ab_off + j]) * d_col[nb + j];
                fin[fo + n + j] = (dr * b[ab_off + j]) * d_col[nb + n + j];
            }
            for j in 0..k { fin[fo + 2 * n + j] = (dr * c[c_off + j]) * d_col[p_col0 + j]; }
            rs[nk + r] = r_norm[nb + r];
        }
    }

    let piv_off = m1 * n;
    for col in 0..rp {
        let mut pr = col;
        let mut best = -1.0f64;
        for r in col..rp {
            let v = fin[r * rp + col].abs();
            if v > best { best = v; pr = r; }
        }
        let pval = fin[pr * rp + col];
        let pmag = pval.abs();
        let scale = rs[pr];
        if !pval.is_finite() || pmag == 0.0 || pmag <= 1.0e-14 * scale { return None; }
        if pr != col {
            let oc = col * rp;
            let op = pr * rp;
            for j in col..rp { fin.swap(oc + j, op + j); }
            rs.swap(col, pr);
        }
        piv[piv_off + col] = pr;
        let oc = col * rp;
        for r in (col + 1)..rp {
            let oj = r * rp;
            let a_jc = fin[oj + col];
            if a_jc == 0.0 { continue; }
            let mult = a_jc / pval;
            fin[oj + col] = mult;
            for j in (col + 1)..rp { let v = fin[oc + j]; fin[oj + j] -= mult * v; }
        }
    }
    Some(AbdFactor { m, n, k, u, l, fin, piv, d_row, d_col })
}

fn abd_solve(fac: &AbdFactor, rhs: &[f64], z: &mut [f64]) {
    let (m, n, k) = (fac.m, fac.n, fac.k);
    let nk = n + k;
    let rp = n + nk;
    let cp = n + rp;
    let m1 = m - 1;
    let nvars = (m + 1) * n + k;
    let mut srhs = vec![0.0; nvars];
    for i in 0..nvars { srhs[i] = rhs[i] * fac.d_row[i]; }
    let mut prhs = vec![0.0; rp];
    let mut rhs_u = vec![0.0; m1 * n];

    prhs[0..nk].copy_from_slice(&srhs[m * n..m * n + nk]);
    for blk in 0..m1 {
        let base = blk * n;
        prhs[nk..rp].copy_from_slice(&srhs[base..base + n]);
        for c in 0..n {
            let pr = fac.piv[base + c];
            if pr != c { prhs.swap(c, pr); }
            let pc = prhs[c];
            for j in (c + 1)..n {
                let mult = fac.u[(base + j) * cp + c];
                if mult != 0.0 { prhs[j] -= mult * pc; }
            }
            let loff = (base + c) * nk;
            for s in 0..nk {
                let mult = fac.l[loff + s];
                if mult != 0.0 { prhs[n + s] -= mult * pc; }
            }
        }
        rhs_u[base..base + n].copy_from_slice(&prhs[0..n]);
        prhs.copy_within(n..rp, 0);
    }

    let piv_off = m1 * n;
    prhs[nk..rp].copy_from_slice(&srhs[piv_off..piv_off + n]);
    for c in 0..rp {
        let pr = fac.piv[piv_off + c];
        if pr != c { prhs.swap(c, pr); }
        let pc = prhs[c];
        for j in (c + 1)..rp {
            let mult = fac.fin[j * rp + c];
            if mult != 0.0 { prhs[j] -= mult * pc; }
        }
    }
    for r in (0..rp).rev() {
        let row = &fac.fin[r * rp..r * rp + rp];
        let mut sum = 0.0;
        for j in (r + 1)..rp { sum += row[j] * prhs[j]; }
        prhs[r] = (prhs[r] - sum) / row[r];
    }
    z[piv_off..piv_off + rp].copy_from_slice(&prhs[0..rp]);

    let zm_off = m * n;
    let p_off = (m + 1) * n;
    for blk in (0..m1).rev() {
        let base = blk * n;
        for r in (0..n).rev() {
            let urow = &fac.u[(base + r) * cp..(base + r) * cp + cp];
            let mut sum = 0.0;
            for j in (r + 1)..(2 * n) { sum += urow[j] * z[base + j]; }
            for j in 0..n { sum += urow[2 * n + j] * z[zm_off + j]; }
            for j in 0..k { sum += urow[3 * n + j] * z[p_off + j]; }
            z[base + r] = (rhs_u[base + r] - sum) / urow[r];
        }
    }
    for i in 0..nvars { z[i] *= fac.d_col[i]; }
}

fn fd_perturb(v: f64) -> f64 {
    let d = FD_EPS * (1.0 + v.abs());
    let vp = v + d;
    if vp.is_finite() && (vp - v) != 0.0 { vp } else { v - d }
}

fn hermite_eval_point(x: &[f64], y: &[f64], f: &[f64], n: usize, xq: f64, s_out: &mut [f64]) {
    let mut lo = 0usize;
    let mut hi = x.len() - 1;
    while hi - lo > 1 {
        let mid = lo + ((hi - lo) >> 1);
        if xq < x[mid] { hi = mid; } else { lo = mid; }
    }
    let h = x[lo + 1] - x[lo];
    let tv = (xq - x[lo]) / h;
    let o0 = lo * n;
    let o1 = (lo + 1) * n;
    for j in 0..n {
        let (y0, y1, f0, f1) = (y[o0 + j], y[o1 + j], f[o0 + j], f[o1 + j]);
        let dy = y1 - y0;
        let a1 = h * f0;
        let a2 = 3.0 * dy - h * (2.0 * f0 + f1);
        let a3 = h * (f0 + f1) - 2.0 * dy;
        s_out[j] = y0 + tv * (a1 + tv * (a2 + tv * a3));
    }
}

fn vec_norm2(v: &[f64]) -> f64 {
    let mut s = 0.0f64;
    for &x in v {
        s = s.max(x.abs());
    }
    if s == 0.0 {
        return 0.0;
    }
    let inv = 1.0 / s;
    let mut acc = 0.0;
    for &x in v {
        let q = x * inv;
        acc += q * q;
    }
    s * acc.sqrt()
}

fn colloc_residual<F, G>(
    fun: &F, bc: &G, x: &[f64], y: &[f64], p: &[f64],
    m: usize, n: usize, k: usize,
    res: &mut [f64], fn_v: &mut [f64], ym: &mut [f64], fm: &mut [f64],
) -> bool
where
    F: Fn(f64, &[f64], &[f64], &mut [f64]),
    G: Fn(&[f64], &[f64], &[f64], &mut [f64]),
{
    let nx = m + 1;
    for i in 0..nx {
        fun(x[i], &y[i * n..i * n + n], p, &mut fn_v[i * n..i * n + n]);
        if !fn_v[i * n..i * n + n].iter().all(|v| v.is_finite()) { return false; }
    }
    for i in 0..m {
        let h = x[i + 1] - x[i];
        let xm = x[i] + 0.5 * h;
        let h8 = 0.125 * h;
        let h6 = h / 6.0;
        let o0 = i * n;
        let o1 = (i + 1) * n;
        for j in 0..n {
            ym[o0 + j] = 0.5 * (y[o0 + j] + y[o1 + j]) + h8 * (fn_v[o0 + j] - fn_v[o1 + j]);
        }
        fun(xm, &ym[o0..o0 + n], p, &mut fm[o0..o0 + n]);
        for j in 0..n {
            if !fm[o0 + j].is_finite() { return false; }
            res[o0 + j] = (y[o1 + j] - y[o0 + j]) - h6 * (fn_v[o0 + j] + 4.0 * fm[o0 + j] + fn_v[o1 + j]);
            if !res[o0 + j].is_finite() { return false; }
        }
    }
    bc(&y[0..n], &y[m * n..m * n + n], p, &mut res[m * n..m * n + n + k]);
    res[m * n..m * n + n + k].iter().all(|v| v.is_finite())
}

fn fd_point_jac<F: Fn(f64, &[f64], &[f64], &mut [f64])>(
    fun: &F, x: f64, y: &[f64], p: &[f64], f0: &[f64],
    n: usize, k: usize, jy: &mut [f64], jp: &mut [f64],
) {
    let mut yp = [0.0f64; 8];
    let mut pp = [0.0f64; 8];
    let mut f1 = [0.0f64; 8];
    yp[..n].copy_from_slice(y);
    for col in 0..n {
        let vj = y[col];
        let vp = fd_perturb(vj);
        let inv_d = 1.0 / (vp - vj);
        yp[col] = vp;
        fun(x, &yp[..n], p, &mut f1[..n]);
        yp[col] = vj;
        for r in 0..n {
            jy[r * n + col] = (f1[r] - f0[r]) * inv_d;
        }
    }
    if k > 0 {
        pp[..k].copy_from_slice(p);
        for col in 0..k {
            let vj = p[col];
            let vp = fd_perturb(vj);
            let inv_d = 1.0 / (vp - vj);
            pp[col] = vp;
            fun(x, y, &pp[..k], &mut f1[..n]);
            pp[col] = vj;
            for r in 0..n {
                jp[r * k + col] = (f1[r] - f0[r]) * inv_d;
            }
        }
    }
}

fn colloc_jacobian<F, G>(
    fun: &F, bc: &G, x: &[f64], y: &[f64], p: &[f64],
    res: &[f64], fn_v: &[f64], ym: &[f64], fm: &[f64],
    m: usize, n: usize, k: usize,
    a: &mut [f64], b: &mut [f64], c: &mut [f64],
    ga: &mut [f64], gb: &mut [f64], gp: &mut [f64],
) where
    F: Fn(f64, &[f64], &[f64], &mut [f64]),
    G: Fn(&[f64], &[f64], &[f64], &mut [f64]),
{
    let nk = n + k;
    let ya = &y[0..n];
    let yb = &y[m * n..m * n + n];
    let g0 = &res[m * n..m * n + nk];
    let mut tmp = [0.0f64; 8];
    let mut g1 = [0.0f64; 16];

    tmp[..n].copy_from_slice(ya);
    for col in 0..n {
        let vj = ya[col]; let vp = fd_perturb(vj); let inv_d = 1.0 / (vp - vj);
        tmp[col] = vp; bc(&tmp[..n], yb, p, &mut g1[..nk]); tmp[col] = vj;
        for r in 0..nk { ga[r * n + col] = (g1[r] - g0[r]) * inv_d; }
    }
    tmp[..n].copy_from_slice(yb);
    for col in 0..n {
        let vj = yb[col]; let vp = fd_perturb(vj); let inv_d = 1.0 / (vp - vj);
        tmp[col] = vp; bc(ya, &tmp[..n], p, &mut g1[..nk]); tmp[col] = vj;
        for r in 0..nk { gb[r * n + col] = (g1[r] - g0[r]) * inv_d; }
    }
    if k > 0 {
        tmp[..k].copy_from_slice(p);
        for col in 0..k {
            let vj = p[col]; let vp = fd_perturb(vj); let inv_d = 1.0 / (vp - vj);
            tmp[col] = vp; bc(ya, yb, &tmp[..k], &mut g1[..nk]); tmp[col] = vj;
            for r in 0..nk { gp[r * k + col] = (g1[r] - g0[r]) * inv_d; }
        }
    }

    let (mut j0, mut j1, mut jm) = ([0.0f64; 64], [0.0f64; 64], [0.0f64; 64]);
    let (mut p0, mut p1, mut pm) = ([0.0f64; 32], [0.0f64; 32], [0.0f64; 32]);
    fd_point_jac(fun, x[0], &y[0..n], p, &fn_v[0..n], n, k, &mut j0, &mut p0);
    for i in 0..m {
        let h = x[i + 1] - x[i];
        let xm = x[i] + 0.5 * h;
        let h6 = h / 6.0;
        let h2_12 = (h * h) / 12.0;
        let o0 = i * n;
        let o1 = (i + 1) * n;
        fd_point_jac(fun, x[i + 1], &y[o1..o1 + n], p, &fn_v[o1..o1 + n], n, k, &mut j1, &mut p1);
        fd_point_jac(fun, xm, &ym[o0..o0 + n], p, &fm[o0..o0 + n], n, k, &mut jm, &mut pm);
        let ab_base = i * n * n;
        let c_base = i * n * k;
        for r in 0..n {
            for col in 0..n {
                let (mut jmj0, mut jmj1) = (0.0, 0.0);
                for t in 0..n {
                    jmj0 += jm[r * n + t] * j0[t * n + col];
                    jmj1 += jm[r * n + t] * j1[t * n + col];
                }
                let diag = if r == col { 1.0 } else { 0.0 };
                a[ab_base + r * n + col] = -diag - h6 * (j0[r * n + col] + 2.0 * jm[r * n + col]) - h2_12 * jmj0;
                b[ab_base + r * n + col] = diag - h6 * (j1[r * n + col] + 2.0 * jm[r * n + col]) + h2_12 * jmj1;
            }
            for col in 0..k {
                let mut jmdp = 0.0;
                for t in 0..n {
                    jmdp += jm[r * n + t] * (p0[t * k + col] - p1[t * k + col]);
                }
                c[c_base + r * k + col] = -h6 * (p0[r * k + col] + 4.0 * pm[r * k + col] + p1[r * k + col]) - h2_12 * jmdp;
            }
        }
        j0[..n * n].copy_from_slice(&j1[..n * n]);
        if k > 0 { p0[..n * k].copy_from_slice(&p1[..n * k]); }
    }
}

fn newton_converged(x: &[f64], res: &[f64], fm: &[f64], m: usize, n: usize, k: usize, col_tol: f64, bc_tol: f64) -> bool {
    let mut ce = 0.0f64;
    for i in 0..m {
        let h = x[i + 1] - x[i];
        let o0 = i * n;
        for j in 0..n {
            ce = ce.max((1.5 * res[o0 + j]).abs() / (h * (1.0 + fm[o0 + j].abs())));
        }
    }
    let mut be = 0.0f64;
    for r in 0..(n + k) {
        be = be.max(res[m * n + r].abs());
    }
    ce <= col_tol && be <= bc_tol
}

fn lobatto_rms<F: Fn(f64, &[f64], &[f64], &mut [f64])>(
    fun: &F, x: &[f64], y: &[f64], p: &[f64],
    fn_v: &[f64], fm: &[f64], res: &[f64], m: usize, n: usize, rms: &mut [f64],
) {
    let (mut s1, mut s3, mut f1, mut f3) = ([0.0; 8], [0.0; 8], [0.0; 8], [0.0; 8]);
    let w1 = 49.0 / 180.0;
    let w2 = 16.0 / 45.0;
    for i in 0..m {
        let x0 = x[i];
        let h = x[i + 1] - x0;
        let inv_h = 1.0 / h;
        let o0 = i * n;
        let o1 = (i + 1) * n;
        for j in 0..n {
            let (y0, y1, f0, fn1) = (y[o0 + j], y[o1 + j], fn_v[o0 + j], fn_v[o1 + j]);
            let dy = y1 - y0;
            let a1 = h * f0;
            let a2 = 3.0 * dy - h * (2.0 * f0 + fn1);
            let a3 = h * (f0 + fn1) - 2.0 * dy;
            s1[j] = y0 + LOB_T1 * (a1 + LOB_T1 * (a2 + LOB_T1 * a3));
            s3[j] = y0 + LOB_T3 * (a1 + LOB_T3 * (a2 + LOB_T3 * a3));
        }
        fun(x0 + LOB_T1 * h, &s1[..n], p, &mut f1[..n]);
        fun(x0 + LOB_T3 * h, &s3[..n], p, &mut f3[..n]);
        let (mut q1, mut q2, mut q3) = (0.0, 0.0, 0.0);
        for j in 0..n {
            let (y0, y1, f0, fn1) = (y[o0 + j], y[o1 + j], fn_v[o0 + j], fn_v[o1 + j]);
            let dy = y1 - y0;
            let a1 = h * f0;
            let a2 = 3.0 * dy - h * (2.0 * f0 + fn1);
            let a3 = h * (f0 + fn1) - 2.0 * dy;
            let sp1 = inv_h * (a1 + LOB_T1 * (2.0 * a2 + 3.0 * LOB_T1 * a3));
            let sp3 = inv_h * (a1 + LOB_T3 * (2.0 * a2 + 3.0 * LOB_T3 * a3));
            let r1 = (sp1 - f1[j]) / (1.0 + f1[j].abs());
            let r2 = (1.5 * res[o0 + j]) / (h * (1.0 + fm[o0 + j].abs()));
            let r3 = (sp3 - f3[j]) / (1.0 + f3[j].abs());
            q1 += r1 * r1; q2 += r2 * r2; q3 += r3 * r3;
        }
        let integ = w1 * (q1 + q3) + w2 * q2;
        rms[i] = integ.max(0.0).sqrt();
    }
}

struct BvpSol {
    x: Vec<f64>,
    y: Vec<f64>,
    f: Vec<f64>,
    p: Vec<f64>,
}

fn bvp_solve<F, G>(
    fun: F, bc: G, x0: &[f64], y0: &[f64], p0: &[f64],
    n: usize, k: usize, tol: f64, max_nodes: usize,
) -> BvpSol
where
    F: Fn(f64, &[f64], &[f64], &mut [f64]),
    G: Fn(&[f64], &[f64], &[f64], &mut [f64]),
{
    let mut x = x0.to_vec();
    let mut y = y0.to_vec();
    let mut p = p0.to_vec();
    let col_tol = (0.05 * tol).min(1.0e-4).max(1.0e-13);
    let mut fn_v = Vec::new();

    for mesh_it in 0..=40 {
        let nx = x.len();
        let m = nx - 1;
        let nk = n + k;
        let nvars = nx * n + k;
        let mut res = vec![0.0; nvars];
        let mut res2 = vec![0.0; nvars];
        let mut neg_r = vec![0.0; nvars];
        fn_v = vec![0.0; nx * n];
        let mut fn2 = vec![0.0; nx * n];
        let mut ym = vec![0.0; m * n];
        let mut ym2 = vec![0.0; m * n];
        let mut fm = vec![0.0; m * n];
        let mut fm2 = vec![0.0; m * n];
        let mut dz = vec![0.0; nvars];
        let mut dz_sim = vec![0.0; nvars];
        let mut y_try = vec![0.0; nx * n];
        let mut p_try = vec![0.0; k];
        let mut a = vec![0.0; m * n * n];
        let mut b = vec![0.0; m * n * n];
        let mut c = vec![0.0; m * n * k];
        let mut ga = vec![0.0; nk * n];
        let mut gb = vec![0.0; nk * n];
        let mut gp = vec![0.0; nk * k];
        let mut rms = vec![0.0; m];

        colloc_residual(&fun, &bc, &x, &y, &p, m, n, k, &mut res, &mut fn_v, &mut ym, &mut fm);
        let mut fac: Option<AbdFactor> = None;
        let mut jac_fresh = false;
        let mut reuse_cnt = 0usize;
        let mut n_conv = false;

        for _ in 0..30 {
            if fac.is_none() {
                colloc_jacobian(&fun, &bc, &x, &y, &p, &res, &fn_v, &ym, &fm, m, n, k,
                                &mut a, &mut b, &mut c, &mut ga, &mut gb, &mut gp);
                fac = abd_factor(&a, &b, &c, &ga, &gb, &gp, m, n, k);
                if fac.is_none() { break; }
                for i in 0..nvars { neg_r[i] = -res[i]; }
                abd_solve(fac.as_ref().unwrap(), &neg_r, &mut dz);
                jac_fresh = true; reuse_cnt = 0;
            }
            let cost0 = vec_norm2(&dz);
            if cost0 == 0.0 {
                if newton_converged(&x, &res, &fm, m, n, k, col_tol, tol) { n_conv = true; break; }
                if !jac_fresh { fac = None; continue; } else { break; }
            }

            let mut alpha = 1.0;
            let mut accepted = false;
            for _ in 0..8 {
                for i in 0..(nx * n) { y_try[i] = y[i] + alpha * dz[i]; }
                for i in 0..k { p_try[i] = p[i] + alpha * dz[nx * n + i]; }
                if !colloc_residual(&fun, &bc, &x, &y_try, &p_try, m, n, k, &mut res2, &mut fn2, &mut ym2, &mut fm2) {
                    alpha *= 0.5; continue;
                }
                for i in 0..nvars { neg_r[i] = -res2[i]; }
                abd_solve(fac.as_ref().unwrap(), &neg_r, &mut dz_sim);
                let cost1 = vec_norm2(&dz_sim);
                let sn_new = vec_norm2(&y_try).max(vec_norm2(&p_try));
                let step_lim = (tol * sn_new).max(1.0e-30);
                let ro_base = sn_new.max(1.0e-30);
                let conv_ok = newton_converged(&x, &res2, &fm2, m, n, k, col_tol, tol) && cost1 <= step_lim;
                let ro_ok = alpha == 1.0 && cost1 <= 1.0e-13 * ro_base &&
                            newton_converged(&x, &res2, &fm2, m, n, k, tol, tol);
                if conv_ok || ro_ok || cost1 < (1.0 - 0.1 * alpha) * cost0 {
                    y.copy_from_slice(&y_try); p.copy_from_slice(&p_try);
                    res.copy_from_slice(&res2); fn_v.copy_from_slice(&fn2);
                    ym.copy_from_slice(&ym2); fm.copy_from_slice(&fm2);
                    accepted = true;
                    if conv_ok || ro_ok { n_conv = true; break; }
                    if alpha == 1.0 && cost1 <= 0.5 * cost0 && reuse_cnt < 4 {
                        dz.copy_from_slice(&dz_sim);
                        jac_fresh = false; reuse_cnt += 1;
                    } else {
                        fac = None; jac_fresh = false; reuse_cnt = 0;
                    }
                    break;
                }
                alpha *= 0.5;
            }
            if n_conv { break; }
            if !accepted { if !jac_fresh { fac = None; continue; } else { break; } }
        }

        lobatto_rms(&fun, &x, &y, &p, &fn_v, &fm, &res, m, n, &mut rms);
        let mres = rms.iter().copied().fold(0.0f64, f64::max);
        let bce = res[m * n..m * n + nk].iter().map(|v| v.abs()).fold(0.0f64, f64::max);
        if (n_conv && bce <= tol && mres <= tol) || !n_conv || mesh_it == 40 {
            break;
        }
        let mut ins = vec![0usize; m];
        let mut tot = 0usize;
        for i in 0..m {
            let (x0i, x1i) = (x[i], x[i + 1]);
            let h = x1i - x0i;
            if rms[i] <= tol { ins[i] = 0; }
            else if rms[i] > 100.0 * tol {
                let xa = x0i + h / 3.0;
                let xb = x0i + 2.0 * (h / 3.0);
                ins[i] = if x0i < xa && xa < xb && xb < x1i { 2 } else if x0i < x0i + 0.5 * h && x0i + 0.5 * h < x1i { 1 } else { 0 };
            } else {
                let xm = x0i + 0.5 * h;
                ins[i] = if x0i < xm && xm < x1i { 1 } else { 0 };
            }
            tot += ins[i];
        }
        if tot == 0 || nx + tot > max_nodes { break; }
        let nx_new = nx + tot;
        let mut xn = vec![0.0; nx_new];
        let mut yn = vec![0.0; nx_new * n];
        let mut dst = 0usize;
        for i in 0..m {
            let (x0i, h) = (x[i], x[i + 1] - x[i]);
            xn[dst] = x0i;
            yn[dst * n..dst * n + n].copy_from_slice(&y[i * n..i * n + n]);
            dst += 1;
            if ins[i] == 1 {
                xn[dst] = x0i + 0.5 * h;
                hermite_eval_point(&x, &y, &fn_v, n, xn[dst], &mut yn[dst * n..dst * n + n]);
                dst += 1;
            } else if ins[i] == 2 {
                let h3 = h / 3.0;
                xn[dst] = x0i + h3;
                hermite_eval_point(&x, &y, &fn_v, n, xn[dst], &mut yn[dst * n..dst * n + n]);
                dst += 1;
                xn[dst] = x0i + 2.0 * h3;
                hermite_eval_point(&x, &y, &fn_v, n, xn[dst], &mut yn[dst * n..dst * n + n]);
                dst += 1;
            }
        }
        xn[dst] = x[m];
        yn[dst * n..dst * n + n].copy_from_slice(&y[m * n..m * n + n]);
        x = xn; y = yn;
    }
    BvpSol { x, y, f: fn_v, p }
}

fn linspace(a: f64, b: f64, n: usize) -> Vec<f64> {
    (0..n).map(|i| if i == n - 1 { b } else { a + (b - a) * (i as f64 / (n - 1) as f64) }).collect()
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let work = args.get(1).map(|s| s.as_str()).unwrap_or("");
    if work == "suite20" {
        let xb = linspace(0.0, 1.0, 11);
        let yb = vec![0.0; 22];
        let xm = linspace(0.0, PI_VAL, 21);
        let mut ym = vec![0.0; 42];
        for i in 0..21 { ym[2 * i] = (2.0 * xm[i]).cos(); ym[2 * i + 1] = -2.0 * (2.0 * xm[i]).sin(); }
        let pm = vec![7.0];
        let xbl = linspace(0.0, 12.0, 13);
        let mut ybl = vec![0.0; 39];
        for i in 0..13 { ybl[3 * i] = xbl[i]; ybl[3 * i + 1] = 1.0; }
        let mut s1 = BvpSol { x: vec![], y: vec![], f: vec![], p: vec![] };
        let mut s2 = BvpSol { x: vec![], y: vec![], f: vec![], p: vec![] };
        let mut s3 = BvpSol { x: vec![], y: vec![], f: vec![], p: vec![] };
        let t0 = Instant::now();
        for _ in 0..20 {
            s1 = bvp_solve(
                |_x, y, _p, out| { out[0] = y[1]; out[1] = -y[0].exp(); },
                |ya, yb, _p, out| { out[0] = ya[0]; out[1] = yb[0]; },
                &xb, &yb, &[], 2, 0, 1.0e-6, 15000,
            );
            s2 = bvp_solve(
                |x, y, p, out| { out[0] = y[1]; out[1] = -(p[0] - 10.0 * (2.0 * x).cos()) * y[0]; },
                |ya, yb, _p, out| { out[0] = ya[1]; out[1] = yb[1]; out[2] = ya[0] - 1.0; },
                &xm, &ym, &pm, 2, 1, 1.0e-6, 15000,
            );
            s3 = bvp_solve(
                |_x, y, _p, out| { out[0] = y[1]; out[1] = y[2]; out[2] = -0.5 * y[0] * y[2]; },
                |ya, yb, _p, out| { out[0] = ya[0]; out[1] = ya[1]; out[2] = yb[1] - 1.0; },
                &xbl, &ybl, &[], 3, 0, 1.0e-6, 15000,
            );
        }
        let ns = t0.elapsed().as_nanos();
        let (mut e1a, mut e1b, mut e2, mut e3a, mut e3b) = ([0.0; 2], [0.0; 2], [0.0; 2], [0.0; 3], [0.0; 3]);
        hermite_eval_point(&s1.x, &s1.y, &s1.f, 2, 0.5, &mut e1a);
        hermite_eval_point(&s1.x, &s1.y, &s1.f, 2, 0.0, &mut e1b);
        hermite_eval_point(&s2.x, &s2.y, &s2.f, 2, PI_VAL, &mut e2);
        hermite_eval_point(&s3.x, &s3.y, &s3.f, 3, 0.0, &mut e3a);
        hermite_eval_point(&s3.x, &s3.y, &s3.f, 3, 12.0, &mut e3b);
        let vals = [e1a[0], e1b[1], s2.p[0], e2[0], e3a[2], e3b[0]];
        println!("CHECK {} {} {}", digest_vec(&vals), s1.x.len() + s2.x.len() + s3.x.len(), ns);
    } else if work == "layer" {
        let xl = linspace(-1.0, 1.0, 21);
        let mut yl = vec![0.0; 42];
        for i in 0..21 {
            yl[2 * i] = (PI_VAL * xl[i]).cos() + xl[i];
            yl[2 * i + 1] = -PI_VAL * (PI_VAL * xl[i]).sin() + 1.0;
        }
        let t0 = Instant::now();
        let s = bvp_solve(
            |x, y, _p, out| {
                let eps = 1.0e-3;
                let rhs = -eps * PI_VAL * PI_VAL * (PI_VAL * x).cos() - PI_VAL * x * (PI_VAL * x).sin();
                out[0] = y[1];
                out[1] = (rhs - x * y[1]) / eps;
            },
            |ya, yb, _p, out| { out[0] = ya[0] + 2.0; out[1] = yb[0]; },
            &xl, &yl, &[], 2, 0, 1.0e-8, 15000,
        );
        let ns = t0.elapsed().as_nanos();
        let xqs = [-0.5, -0.05, -0.02, 0.0, 0.02, 0.05, 0.5];
        let mut ys = [0.0f64; 14];
        for i in 0..7 { hermite_eval_point(&s.x, &s.y, &s.f, 2, xqs[i], &mut ys[2 * i..2 * i + 2]); }
        println!("CHECK {} {} {}", digest_vec(&ys), s.x.len(), ns);
    } else if work == "abd50" {
        let (m, n, k) = (500usize, 4usize, 2usize);
        let nk = n + k;
        let dim = (m + 1) * n + k;
        let (mut a, mut b, mut c) = (vec![0.0; m * n * n], vec![0.0; m * n * n], vec![0.0; m * n * k]);
        let (mut ga, mut gb, mut gp) = (vec![0.0; nk * n], vec![0.0; nk * n], vec![0.0; nk * k]);
        let mut rhs = vec![0.0; dim];
        let mut z = vec![0.0; dim];
        let mut s = 12345i64;
        s = fill_rand(&mut a, s);
        s = fill_rand(&mut b, s);
        s = fill_rand(&mut c, s);
        s = fill_rand(&mut ga, s);
        s = fill_rand(&mut gb, s);
        s = fill_rand(&mut gp, s);
        let _ = fill_rand(&mut rhs, s);
        for i in 0..m {
            for r in 0..n {
                a[i * n * n + r * n + r] -= 4.0;
                b[i * n * n + r * n + r] += 4.0;
            }
        }
        let t0 = Instant::now();
        for _ in 0..50 {
            let fac = abd_factor(&a, &b, &c, &ga, &gb, &gp, m, n, k).unwrap();
            abd_solve(&fac, &rhs, &mut z);
        }
        let ns = t0.elapsed().as_nanos();
        println!("CHECK {} 50 {}", digest_vec(&z), ns);
    }
}
