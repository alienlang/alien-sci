// Rust reference baseline for the 6-language sparse direct & eigen benchmark.
// Uses 16-accumulator vdot matching Alien's f64-vec-dot and reports in-process compute time.
use std::env;
use std::time::Instant;

#[inline]
fn lcg_step(s: u32) -> u32 {
    s.wrapping_mul(1664525).wrapping_add(1013904223)
}

#[inline]
fn fold6(h: i32, v: f64) -> i32 {
    let x = v * 1.0e6;
    let q = (if x < 0.0 { x - 0.5 } else { x + 0.5 }) as i64;
    (((h as i64) * 65599 + q) & 0x7FFFFFFF) as i32
}

struct Csr {
    nrows: usize,
    ncols: usize,
    indptr: Vec<usize>,
    indices: Vec<usize>,
    data: Vec<f64>,
}

fn csr_poisson_2d(nx: usize, ny: usize) -> Csr {
    let n = nx * ny;
    let nnz = 5 * n - 2 * (nx + ny);
    let mut indptr = vec![0usize; n + 1];
    let mut indices = Vec::with_capacity(nnz);
    let mut data = Vec::with_capacity(nnz);
    for i in 0..nx {
        for j in 0..ny {
            let k = i * ny + j;
            indptr[k] = indices.len();
            if i > 0 { indices.push(k - ny); data.push(-1.0); }
            if j > 0 { indices.push(k - 1); data.push(-1.0); }
            indices.push(k); data.push(4.0);
            if j + 1 < ny { indices.push(k + 1); data.push(-1.0); }
            if i + 1 < nx { indices.push(k + ny); data.push(-1.0); }
        }
    }
    indptr[n] = indices.len();
    Csr { nrows: n, ncols: n, indptr, indices, data }
}

fn csr_transpose(a: &Csr) -> Csr {
    let mut indptr = vec![0usize; a.ncols + 1];
    for &c in &a.indices { indptr[c + 1] += 1; }
    for i in 0..a.ncols { indptr[i + 1] += indptr[i]; }
    let mut cur = indptr[..a.ncols].to_vec();
    let mut indices = vec![0usize; a.indices.len()];
    let mut data = vec![0.0f64; a.data.len()];
    for i in 0..a.nrows {
        for k in a.indptr[i]..a.indptr[i + 1] {
            let c = a.indices[k];
            let pos = cur[c];
            cur[c] += 1;
            indices[pos] = i;
            data[pos] = a.data[k];
        }
    }
    Csr { nrows: a.ncols, ncols: a.nrows, indptr, indices, data }
}

fn csr_from_rect_lcg(m: usize, n: usize, nnz: usize, seed: u32) -> Csr {
    let mut ri = vec![0usize; nnz];
    let mut ci = vec![0usize; nnz];
    let mut vi = vec![0.0f64; nnz];
    let mut s = seed;
    for k in 0..nnz {
        s = lcg_step(s); ri[k] = ((s >> 8) as usize) % m;
        s = lcg_step(s); ci[k] = ((s >> 8) as usize) % n;
        s = lcg_step(s); vi[k] = ((s >> 8) as f64) * 1.1920928955078125e-7 - 1.0;
    }
    let mut p = vec![0usize; m + 1];
    for &r in &ri { p[r + 1] += 1; }
    for i in 0..m { p[i + 1] += p[i]; }
    let mut cur = p[..m].to_vec();
    let mut ind = vec![0usize; nnz];
    let mut dat = vec![0.0f64; nnz];
    for k in 0..nnz {
        let pos = cur[ri[k]]; cur[ri[k]] += 1;
        ind[pos] = ci[k]; dat[pos] = vi[k];
    }
    let raw = Csr { nrows: m, ncols: n, indptr: p, indices: ind, data: dat };
    let t1 = csr_transpose(&raw);
    let t2 = csr_transpose(&t1);
    let mut np = vec![0usize; m + 1];
    let mut ni = Vec::with_capacity(nnz);
    let mut nd = Vec::with_capacity(nnz);
    for i in 0..m {
        np[i] = ni.len();
        let rstart = ni.len();
        for k in t2.indptr[i]..t2.indptr[i + 1] {
            let c = t2.indices[k];
            let v = t2.data[k];
            if ni.len() > rstart && ni[ni.len() - 1] == c {
                let last = nd.len() - 1;
                nd[last] += v;
            } else {
                ni.push(c);
                nd.push(v);
            }
        }
    }
    np[m] = ni.len();
    Csr { nrows: m, ncols: n, indptr: np, indices: ni, data: nd }
}

fn spmv(a: &Csr, x: &[f64], y: &mut [f64]) {
    for i in 0..a.nrows {
        let mut s = 0.0;
        for k in a.indptr[i]..a.indptr[i + 1] {
            s += a.data[k] * x[a.indices[k]];
        }
        y[i] = s;
    }
}

#[inline]
fn amd_flip(x: i32) -> i32 { -2 - x }

fn amd_order(a: &Csr) -> Vec<usize> {
    let n = a.nrows;
    let mut nnz_off = 0usize;
    for i in 0..n {
        for k in a.indptr[i]..a.indptr[i + 1] {
            if a.indices[k] != i { nnz_off += 1; }
        }
    }
    let iwmax = nnz_off + nnz_off / 5 + 2 * n + 64;
    let mut pe = vec![-1i32; n + 1];
    let mut nv = vec![1i32; n + 1];
    let mut vlen = vec![0i32; n + 1];
    let mut elen = vec![0i32; n + 1];
    let mut w = vec![1i32; n + 1];
    let mut deg = vec![0i32; n + 1];
    let mut head = vec![-1i32; n + 1];
    let mut nxt = vec![-1i32; n + 1];
    let mut last = vec![-1i32; n + 1];
    let mut hhead = vec![-1i32; n + 1];
    let mut hval = vec![0usize; n + 1];
    let mut hmark = vec![0i32; n + 1];
    let mut iw = vec![0i32; iwmax];
    let mut pfree = 0usize;
    let mut nel = 0i32;
    for i in 0..n {
        pe[i] = pfree as i32;
        for k in a.indptr[i]..a.indptr[i + 1] {
            if a.indices[k] != i { iw[pfree] = a.indices[k] as i32; pfree += 1; }
        }
        let dg = pfree as i32 - pe[i];
        vlen[i] = dg; deg[i] = dg;
        if dg == 0 {
            pe[i] = -1; elen[i] = amd_flip(nel); nel += 1; w[i] = 0;
        } else {
            let d = dg as usize;
            let h = head[d]; nxt[i] = h; last[i] = -1;
            if h >= 0 { last[h as usize] = i as i32; }
            head[d] = i as i32;
        }
    }
    let mut mindeg = 0usize;
    let mut wflg = 2i32;
    let mut lemax = 0i32;
    let mut stamp = 0i32;
    let n_i32 = n as i32;
    while nel < n_i32 {
        while mindeg < n && head[mindeg] < 0 { mindeg += 1; }
        if mindeg >= n { break; }
        let k = head[mindeg] as usize;
        {
            let p = last[k]; let q = nxt[k];
            if q >= 0 { last[q as usize] = p; }
            if p >= 0 { nxt[p as usize] = q; } else { head[mindeg] = q; }
            nxt[k] = -1; last[k] = -1;
        }
        if pfree + n > iwmax {
            for i in 0..n {
                if pe[i] >= 0 && vlen[i] > 0 {
                    let p = pe[i] as usize;
                    let f = iw[p]; iw[p] = amd_flip(i as i32); pe[i] = f;
                }
            }
            let (mut src, mut dst) = (0usize, 0usize);
            while src < pfree {
                let val = iw[src];
                if val <= -2 {
                    let i = amd_flip(val) as usize;
                    let f = pe[i]; let ln = vlen[i] as usize;
                    iw[src] = 0; iw[dst] = f;
                    for t in 1..ln { iw[dst + t] = iw[src + t]; }
                    pe[i] = dst as i32; src += ln; dst += ln;
                } else { src += 1; }
            }
            pfree = dst;
        }
        let (kp, kel, kln, nvk) = (pe[k] as usize, elen[k] as usize, vlen[k] as usize, nv[k]);
        w[k] = 0; elen[k] = amd_flip(nel); vlen[k] = 0; nel += nvk;
        let pk1 = pfree; let mut pk2 = pk1; let mut dk = 0i32;
        for p in kp..kp + kel {
            let e = iw[p] as usize;
            if pe[e] >= 0 && vlen[e] > 0 {
                let ep = pe[e] as usize; let el = vlen[e] as usize;
                for q in ep..ep + el {
                    let j = iw[q] as usize;
                    if j != k && nv[j] > 0 && elen[j] >= 0 {
                        let d = deg[j] as usize; let pr = last[j]; let nx = nxt[j];
                        if nx >= 0 { last[nx as usize] = pr; }
                        if pr >= 0 { nxt[pr as usize] = nx; } else { head[d] = nx; }
                        nxt[j] = -1; last[j] = -1;
                        dk += nv[j]; nv[j] = -nv[j]; iw[pk2] = j as i32; pk2 += 1;
                    }
                }
            }
            pe[e] = amd_flip(k as i32); w[e] = 0; vlen[e] = 0;
        }
        for p in kp + kel..kp + kln {
            let j = iw[p] as usize;
            if j != k && nv[j] > 0 && elen[j] >= 0 {
                let d = deg[j] as usize; let pr = last[j]; let nx = nxt[j];
                if nx >= 0 { last[nx as usize] = pr; }
                if pr >= 0 { nxt[pr as usize] = nx; } else { head[d] = nx; }
                nxt[j] = -1; last[j] = -1;
                dk += nv[j]; nv[j] = -nv[j]; iw[pk2] = j as i32; pk2 += 1;
            }
        }
        if wflg < 2 || wflg + lemax >= 1_000_000_000 {
            for wi in w.iter_mut().take(n) { if *wi != 0 { *wi = 1; } }
            wflg = 2;
        }
        let mark = wflg;
        for pk in pk1..pk2 {
            let i = iw[pk] as usize; let nvi = -nv[i];
            let pi = pe[i] as usize; let eli = elen[i] as usize;
            for p in pi..pi + eli {
                let e = iw[p] as usize;
                if w[e] != 0 { w[e] = (if w[e] >= mark { w[e] } else { deg[e] + mark }) - nvi; }
            }
        }
        for pk in pk1..pk2 {
            let i = iw[pk] as usize;
            let (pi, eli, lni) = (pe[i] as usize, elen[i] as usize, vlen[i] as usize);
            let (mut wpos, mut d_acc, mut h_acc) = (pi, 0i32, 0usize);
            for p in pi..pi + eli {
                let e = iw[p] as usize; let we = w[e];
                if we == 0 { continue; }
                if we == mark { pe[e] = amd_flip(k as i32); w[e] = 0; vlen[e] = 0; }
                else {
                    let de = if we > mark { we - mark } else { deg[e] };
                    iw[wpos] = e as i32; wpos += 1; d_acc += de; h_acc += e;
                }
            }
            let k_slot = wpos;
            for p in pi + eli..pi + lni {
                let j = iw[p] as usize;
                if j == i || j == k || nv[j] <= 0 || elen[j] < 0 { continue; }
                iw[wpos] = j as i32; wpos += 1; d_acc += nv[j]; h_acc += j;
            }
            if wpos > k_slot { iw[wpos] = iw[k_slot]; iw[k_slot] = k as i32; }
            else { iw[k_slot] = k as i32; }
            elen[i] = (k_slot - pi + 1) as i32;
            vlen[i] = (wpos - pi + 1) as i32;
            if d_acc < deg[i] { deg[i] = d_acc; }
            let h = (h_acc + k) % n;
            hval[i] = h; nxt[i] = hhead[h]; hhead[h] = i as i32;
        }
        for pk in pk1..pk2 {
            let i = iw[pk] as usize; let h = hval[i];
            if hhead[h] < 0 { continue; }
            let mut i1 = hhead[h]; hhead[h] = -1;
            while i1 >= 0 {
                let i1u = i1 as usize;
                let mut cur = nxt[i1u];
                if cur < 0 { break; }
                stamp += 1;
                if stamp >= 1_000_000_000 { hmark[..n].fill(0); stamp = 1; }
                let (p1, ln1, el1) = (pe[i1u] as usize, vlen[i1u] as usize, elen[i1u]);
                for p in p1..p1 + ln1 { hmark[iw[p] as usize] = stamp; }
                let mut prev = i1u;
                while cur >= 0 {
                    let cu = cur as usize; let nx = nxt[cu];
                    let matched = vlen[cu] as usize == ln1 && elen[cu] == el1 && {
                        let pc = pe[cu] as usize;
                        (pc..pc + ln1).all(|p| hmark[iw[p] as usize] == stamp)
                    };
                    if matched {
                        nv[i1u] += nv[cu]; pe[cu] = amd_flip(i1); nv[cu] = 0; vlen[cu] = 0; elen[cu] = -1;
                        nxt[prev] = nx;
                    } else { prev = cu; }
                    cur = nx;
                }
                i1 = nxt[i1u];
            }
        }
        let mut wpos = pk1; let rem = n_i32 - nel;
        for pk in pk1..pk2 {
            let i = iw[pk] as usize;
            if nv[i] == 0 { continue; }
            let nvi = -nv[i]; nv[i] = nvi;
            let d0 = (deg[i] + dk - nvi).min(rem - nvi).max(0);
            deg[i] = d0;
            let du = d0 as usize;
            let h = head[du]; nxt[i] = h; last[i] = -1;
            if h >= 0 { last[h as usize] = i as i32; }
            head[du] = i as i32;
            if du < mindeg { mindeg = du; }
            iw[wpos] = i as i32; wpos += 1;
        }
        pfree = wpos;
        let len_k = (pfree - pk1) as i32;
        let nlemax = dk.max(lemax); wflg = mark + lemax + 1; lemax = nlemax;
        if len_k == 0 { pe[k] = -1; vlen[k] = 0; w[k] = 0; }
        else { pe[k] = pk1 as i32; vlen[k] = len_k; w[k] = 1; deg[k] = dk; }
    }
    let mut perm = vec![0usize; n];
    let mut cursor = vec![0usize; n];
    for i in 0..n {
        if nv[i] > 0 { let pos = amd_flip(elen[i]) as usize; perm[pos] = i; cursor[i] = pos + 1; }
    }
    for i in 0..n {
        if nv[i] == 0 {
            let mut r = i;
            while nv[r] == 0 { r = amd_flip(pe[r]) as usize; }
            perm[cursor[r]] = i; cursor[r] += 1;
        }
    }
    perm
}

fn permute_sym(a: &Csr, perm: &[usize]) -> Csr {
    let n = a.nrows;
    let mut inv = vec![0usize; n];
    for (i, &p) in perm.iter().enumerate() { inv[p] = i; }
    let mut np = vec![0usize; n + 1];
    let mut ni = Vec::with_capacity(a.indices.len());
    let mut nd = Vec::with_capacity(a.data.len());
    for r in 0..n {
        np[r] = ni.len();
        let old_r = perm[r];
        for k in a.indptr[old_r]..a.indptr[old_r + 1] {
            ni.push(inv[a.indices[k]]); nd.push(a.data[k]);
        }
    }
    np[n] = ni.len();
    let raw = Csr { nrows: n, ncols: n, indptr: np, indices: ni, data: nd };
    csr_transpose(&csr_transpose(&raw))
}

fn uf_find(anc: &mut [usize], mut x: usize) -> usize {
    let mut r = x;
    while anc[r] != r { r = anc[r]; }
    while anc[x] != r { let p = anc[x]; anc[x] = r; x = p; }
    r
}

fn run_chol64() {
    let t0 = Instant::now();
    let a = csr_poisson_2d(64, 64);
    let n = a.nrows;
    let perm = amd_order(&a);
    let c = permute_sym(&a, &perm);
    let mut par = vec![-1i32; n];
    let mut anc = vec![-1i32; n];
    for k in 0..n {
        for p in c.indptr[k]..c.indptr[k + 1] {
            let i = c.indices[p];
            if i >= k { break; }
            let mut u = i as i32;
            while u >= 0 && (u as usize) < k {
                let nx = anc[u as usize]; anc[u as usize] = k as i32;
                if nx < 0 { par[u as usize] = k as i32; break; }
                u = nx;
            }
        }
    }
    let mut head = vec![-1i32; n];
    let mut nxt = vec![-1i32; n];
    for i in (0..n).rev() {
        if par[i] >= 0 { let p = par[i] as usize; nxt[i] = head[p]; head[p] = i as i32; }
    }
    let mut post = Vec::with_capacity(n);
    let mut stk = Vec::with_capacity(n);
    for r in 0..n {
        if par[r] >= 0 { continue; }
        stk.push(r);
        while let Some(&u) = stk.last() {
            let ch = head[u];
            if ch >= 0 { head[u] = nxt[ch as usize]; stk.push(ch as usize); }
            else { post.push(u); stk.pop(); }
        }
    }
    let mut first = vec![-1i32; n];
    for (k, &pk) in post.iter().enumerate() {
        let mut r = pk as i32;
        while r >= 0 && first[r as usize] < 0 { first[r as usize] = k as i32; r = par[r as usize]; }
    }
    let mut maxf = vec![-1i32; n];
    let mut prev = vec![-1i32; n];
    let mut uf: Vec<usize> = (0..n).collect();
    let mut delta = vec![0i32; n];
    for &j in &post {
        let fj = first[j];
        for p in c.indptr[j]..c.indptr[j + 1] {
            let i = c.indices[p];
            if i <= j || fj <= maxf[i] { continue; }
            maxf[i] = fj;
            let jp = prev[i]; prev[i] = j as i32; delta[j] += 1;
            if jp >= 0 { let q = uf_find(&mut uf, jp as usize); delta[q] -= 1; }
        }
        if par[j] >= 0 { uf[j] = par[j] as usize; }
    }
    for i in 0..n {
        if par[i] >= 0 { delta[par[i] as usize] -= 1; }
        if prev[i] < 0 { delta[i] += 1; }
    }
    let mut lp = vec![0usize; n + 1];
    let mut nnz_l = 0usize;
    for j in 0..n {
        lp[j] = nnz_l; nnz_l += delta[j] as usize;
        if par[j] >= 0 { delta[par[j] as usize] += delta[j]; }
    }
    lp[n] = nnz_l;
    let mut li = vec![0usize; nnz_l];
    let mut lx = vec![0.0f64; nnz_l];
    let mut cur = lp[..n].to_vec();
    let mut s = vec![0usize; n];
    let mut mark = vec![-1i32; n];
    let mut x = vec![0.0f64; n];
    for k in 0..n {
        let mut top = n; mark[k] = k as i32;
        let mut d = 0.0;
        for p in c.indptr[k]..c.indptr[k + 1] {
            let j = c.indices[p];
            if j > k { break; }
            if j == k { d = c.data[p]; continue; }
            x[j] = c.data[p];
            let mut plen = 0usize; let mut u = j as i32;
            while u >= 0 && mark[u as usize] != k as i32 {
                mark[u as usize] = k as i32; s[plen] = u as usize; plen += 1; u = par[u as usize];
            }
            while plen > 0 { plen -= 1; top -= 1; s[top] = s[plen]; }
        }
        for idx in top..n {
            let i = s[idx];
            let lki = x[i] / lx[lp[i]];
            x[i] = 0.0;
            for p in lp[i] + 1..cur[i] { x[li[p]] -= lx[p] * lki; }
            d -= lki * lki;
            let pos = cur[i]; cur[i] += 1; li[pos] = k; lx[pos] = lki;
        }
        let pos = cur[k]; cur[k] += 1; li[pos] = k; lx[pos] = d.sqrt();
    }
    let mut y = vec![0.0f64; n];
    let mut sol = vec![0.0f64; n];
    let mut h = 0i32;
    for r in 0..20 {
        let salt = r * 17;
        for i in 0..n {
            let pi = perm[i];
            y[i] = 1.0 + 0.01 * (((37 * pi + salt) % 193) as f64);
        }
        for j in 0..n {
            let yj = y[j] / lx[lp[j]]; y[j] = yj;
            if yj != 0.0 {
                for p in lp[j] + 1..lp[j + 1] { y[li[p]] -= lx[p] * yj; }
            }
        }
        for j in (0..n).rev() {
            let mut acc = y[j];
            for p in lp[j] + 1..lp[j + 1] { acc -= lx[p] * y[li[p]]; }
            y[j] = acc / lx[lp[j]];
        }
        for i in 0..n { sol[perm[i]] = y[i]; }
        for &v in &sol { h = fold6(h, v); }
    }
    println!("CHECK {} {:.6}", h, t0.elapsed().as_secs_f64() * 1000.0);
}

#[inline]
fn vdot(a: &[f64], b: &[f64]) -> f64 {
    let mut s = [0.0f64; 16];
    let mut ac = a.chunks_exact(16);
    let mut bc = b.chunks_exact(16);
    for (x, y) in ac.by_ref().zip(bc.by_ref()) {
        for k in 0..16 { s[k] += x[k] * y[k]; }
    }
    let tail: f64 = ac.remainder().iter().zip(bc.remainder().iter()).map(|(&x, &y)| x * y).sum();
    ((s[0] + s[1]) + (s[2] + s[3])) + ((s[4] + s[5]) + (s[6] + s[7]))
        + ((s[8] + s[9]) + (s[10] + s[11])) + ((s[12] + s[13]) + (s[14] + s[15])) + tail
}

#[inline]
fn vaxpy(alpha: f64, x: &[f64], y: &mut [f64]) {
    for (yi, &xi) in y.iter_mut().zip(x.iter()) { *yi += alpha * xi; }
}

#[inline]
fn vnorm(a: &[f64]) -> f64 { vdot(a, a).sqrt() }

fn mgs_dgks(q: &[Vec<f64>], w: &mut [f64], cnt: usize) {
    if cnt == 0 { return; }
    let nrm0 = vnorm(w);
    let thr = 1.0e-16 * nrm0;
    for qi in q.iter().take(cnt) {
        let h = vdot(qi, w);
        if h.abs() > thr { vaxpy(-h, qi, w); }
    }
    let nrm1 = vnorm(w);
    if nrm1 < 0.7071067811865476 * nrm0 {
        let thr2 = 1.0e-16 * nrm1;
        for qi in q.iter().take(cnt) {
            let h = vdot(qi, w);
            if h.abs() > thr2 { vaxpy(-h, qi, w); }
        }
    }
}

fn rand_unit_ortho(q: &[Vec<f64>], cnt: usize, out: &mut [f64], seed: &mut u32) {
    for tries in 0..8u32 {
        *seed = lcg_step(seed.wrapping_add(8 - tries));
        let mut s = *seed;
        for o in out.iter_mut() { s = lcg_step(s); *o = ((s >> 8) as f64) * 1.1920928955078125e-7 - 1.0; }
        for _ in 0..2 {
            for qi in q.iter().take(cnt) { vaxpy(-vdot(qi, out), qi, out); }
        }
        let nrm = vnorm(out);
        if nrm > 1.0e-7 { for o in out.iter_mut() { *o /= nrm; } return; }
    }
    for eb in 0..out.len() {
        out.fill(0.0); out[eb] = 1.0;
        for _ in 0..2 {
            for qi in q.iter().take(cnt) { vaxpy(-vdot(qi, out), qi, out); }
        }
        let nrm = vnorm(out);
        if nrm > 1.0e-7 { for o in out.iter_mut() { *o /= nrm; } return; }
    }
}

fn small_sym_eig(tmat: &[f64], m: usize, vals: &mut [f64], ycols: &mut [f64]) {
    let mut a = tmat.to_vec();
    let mut d = vec![0.0f64; m];
    let mut e = vec![0.0f64; m];
    let mut v = vec![0.0f64; m];
    let mut p = vec![0.0f64; m];
    ycols.fill(0.0);
    for j in 0..m { ycols[j * m + j] = 1.0; }
    for k in 0..m.saturating_sub(2) {
        let mut ss = 0.0;
        for i in k + 1..m { ss += a[k * m + i] * a[k * m + i]; }
        let nrm = ss.sqrt();
        if nrm == 0.0 { e[k] = 0.0; continue; }
        let x0 = a[k * m + k + 1];
        let alpha = if x0 < 0.0 { nrm } else { -nrm };
        v[..=k].fill(0.0);
        for i in k + 1..m { v[i] = a[k * m + i]; }
        v[k + 1] = x0 - alpha;
        let vss = vdot(&v[k + 1..], &v[k + 1..]);
        if vss == 0.0 { e[k] = alpha; continue; }
        let beta = 2.0 / vss;
        for i in k + 1..m { p[i] = beta * vdot(&a[i * m + k + 1..i * m + m], &v[k + 1..]); }
        let kappa = 0.5 * beta * vdot(&v[k + 1..], &p[k + 1..]);
        for i in k + 1..m { p[i] -= kappa * v[i]; }
        for i in k + 1..m {
            let (vi, pi) = (v[i], p[i]);
            for j in k + 1..m { a[i * m + j] -= vi * p[j] + pi * v[j]; }
        }
        e[k] = alpha;
        for i in 0..m {
            let mut sc = 0.0;
            for j in k + 1..m { sc += ycols[j * m + i] * v[j]; }
            sc *= beta;
            for j in k + 1..m { ycols[j * m + i] -= sc * v[j]; }
        }
    }
    for i in 0..m { d[i] = a[i * m + i]; }
    if m >= 2 { e[m - 2] = a[(m - 2) * m + (m - 1)]; }
    for l in 0..m {
        let mut iter = 0;
        loop {
            let mut sp = l;
            while sp < m - 1 {
                let dd = d[sp].abs() + d[sp + 1].abs();
                if e[sp].abs() <= 2.220446049250313e-16 * dd { break; }
                sp += 1;
            }
            if sp == l { break; }
            iter += 1;
            if iter > 80 { break; }
            let mut g = (d[l + 1] - d[l]) / (2.0 * e[l]);
            let mut r = g.hypot(1.0);
            g = d[sp] - d[l] + e[l] / (g + r.copysign(g));
            let (mut s, mut c, mut pv) = (1.0, 1.0, 0.0);
            let mut broke = false;
            for i in (l..sp).rev() {
                let (f, b) = (s * e[i], c * e[i]);
                r = f.hypot(g); e[i + 1] = r;
                if r == 0.0 { d[i + 1] -= pv; e[sp] = 0.0; broke = true; break; }
                s = f / r; c = g / r;
                g = d[i + 1] - pv;
                r = (d[i] - g) * s + 2.0 * c * b;
                pv = s * r; d[i + 1] = g + pv; g = c * r - b;
                for row in 0..m {
                    let a0 = ycols[i * m + row]; let a1 = ycols[(i + 1) * m + row];
                    ycols[(i + 1) * m + row] = s * a0 + c * a1;
                    ycols[i * m + row] = c * a0 - s * a1;
                }
            }
            if broke { continue; }
            d[l] -= pv; e[l] = g; e[sp] = 0.0;
        }
    }
    vals.copy_from_slice(&d);
}

fn run_eig10k() {
    let t0 = Instant::now();
    let a = csr_poisson_2d(100, 100);
    let (n, k, m) = (a.nrows, 6usize, 34usize);
    let tol = 1.0e-11;
    let mut seed = 42u32;
    let mut q: Vec<Vec<f64>> = (0..m).map(|_| vec![0.0; n]).collect();
    let mut qn: Vec<Vec<f64>> = (0..m).map(|_| vec![0.0; n]).collect();
    let mut qm = vec![0.0f64; n];
    let mut w = vec![0.0f64; n];
    let mut tmat = vec![0.0f64; m * m];
    let mut vals = vec![0.0f64; m];
    let mut ycols = vec![0.0f64; m * m];
    let mut v0 = vec![0.0f64; n];
    rand_unit_ortho(&q, 0, &mut v0, &mut seed);
    q[0] = v0;
    seed = lcg_step(seed);
    let mut start = 0usize;
    for cyc in 0..500 {
        let mut beta = 0.0;
        for j in start..m {
            spmv(&a, &q[j], &mut w);
            let wn0 = vnorm(&w);
            let alpha = vdot(&q[j], &w);
            vaxpy(-alpha, &q[j], &mut w);
            for i in 0..j {
                let c = tmat[j * m + i];
                if c != 0.0 { vaxpy(-c, &q[i], &mut w); }
            }
            mgs_dgks(&q, &mut w, j + 1);
            let b0 = vnorm(&w);
            tmat[j * m + j] = alpha;
            let defl = b0 == 0.0 || b0 <= 1.0e-14 * wn0;
            beta = if defl { 0.0 } else { b0 };
            if j == m - 1 {
                if defl { rand_unit_ortho(&q, m, &mut qm, &mut seed); }
                else { let inv = 1.0 / beta; for i in 0..n { qm[i] = w[i] * inv; } }
            } else {
                let mut nxt_v = vec![0.0f64; n];
                if defl { rand_unit_ortho(&q, j + 1, &mut nxt_v, &mut seed); }
                else { let inv = 1.0 / beta; for i in 0..n { nxt_v[i] = w[i] * inv; } }
                q[j + 1] = nxt_v;
                tmat[j * m + j + 1] = beta; tmat[(j + 1) * m + j] = beta;
            }
            seed = lcg_step(seed);
        }
        small_sym_eig(&tmat, m, &mut vals, &mut ycols);
        for i in 0..m - 1 {
            let mut best = i;
            for j in i + 1..m { if vals[j] > vals[best] { best = j; } }
            if best != i {
                vals.swap(i, best);
                for r in 0..m { ycols.swap(i * m + r, best * m + r); }
            }
        }
        let scale = vals.iter().fold(0.0f64, |acc, &x| acc.max(x.abs()));
        let mut nconv = 0usize;
        for i in 0..k {
            let rv = (beta * ycols[i * m + (m - 1)]).abs();
            let sc = vals[i].abs().max(1.0e-12 * scale);
            if rv <= tol * sc { nconv += 1; }
        }
        if nconv >= k {
            let mut h = 0i32;
            for &v in vals.iter().take(k) { h = fold6(h, v); }
            println!("CHECK {} {:.6}", h, t0.elapsed().as_secs_f64() * 1000.0);
            return;
        }
        let p = (k + nconv.max(2)).min((m + k) / 2).min(m - 2).max(k);
        tmat.fill(0.0);
        let reorth = (cyc & 3) == 3;
        for i in 0..p {
            let mut tmp = vec![0.0f64; n];
            for j in 0..m {
                let yj = ycols[i * m + j];
                if yj != 0.0 { vaxpy(yj, &q[j], &mut tmp); }
            }
            let mut nr = vnorm(&tmp);
            if reorth || (nr - 1.0).abs() > 1.0e-12 { mgs_dgks(&qn, &mut tmp, i); nr = vnorm(&tmp); }
            if (nr - 1.0).abs() > 1.0e-13 { for t in &mut tmp { *t /= nr; } }
            qn[i] = tmp;
            let si = beta * ycols[i * m + (m - 1)];
            tmat[i * m + i] = vals[i]; tmat[i * m + p] = si; tmat[p * m + i] = si;
        }
        let mut qp = qm.clone();
        mgs_dgks(&qn, &mut qp, p);
        let nr = vnorm(&qp);
        if nr > 1.0e-12 { for t in &mut qp { *t /= nr; } }
        else { rand_unit_ortho(&qn, p, &mut qp, &mut seed); }
        qn[p] = qp;
        std::mem::swap(&mut q, &mut qn);
        start = p;
        seed = lcg_step(seed);
    }
}

fn small_svd(bcols: &[f64], m: usize, s: &mut [f64], pcols: &mut [f64], qcols: &mut [f64]) {
    let mut w = bcols.to_vec();
    qcols.fill(0.0);
    for i in 0..m { qcols[i * m + i] = 1.0; }
    for _ in 0..60 {
        let mut rot = false;
        for p in 0..m - 1 {
            let mut app = vdot(&w[p * m..(p + 1) * m], &w[p * m..(p + 1) * m]);
            for q in p + 1..m {
                let aqq = vdot(&w[q * m..(q + 1) * m], &w[q * m..(q + 1) * m]);
                let apq = vdot(&w[p * m..(p + 1) * m], &w[q * m..(q + 1) * m]);
                if apq == 0.0 || apq.abs() <= 1.0e-15 * app.sqrt() * aqq.sqrt() { continue; }
                rot = true;
                let tau = (aqq - app) / (2.0 * apq);
                let r = 1.0f64.hypot(tau);
                let tv = if tau >= 0.0 { 1.0 / (tau + r) } else { -1.0 / (r - tau) };
                let c = 1.0 / 1.0f64.hypot(tv);
                let sn = c * tv;
                for i in 0..m {
                    let (a0, a1) = (w[p * m + i], w[q * m + i]);
                    w[p * m + i] = c * a0 - sn * a1; w[q * m + i] = sn * a0 + c * a1;
                    let (v0, v1) = (qcols[p * m + i], qcols[q * m + i]);
                    qcols[p * m + i] = c * v0 - sn * v1; qcols[q * m + i] = sn * v0 + c * v1;
                }
                app = vdot(&w[p * m..(p + 1) * m], &w[p * m..(p + 1) * m]);
            }
        }
        if !rot { break; }
    }
    for j in 0..m { s[j] = vnorm(&w[j * m..(j + 1) * m]); }
    for i in 0..m - 1 {
        let mut best = i;
        for j in i + 1..m { if s[j] > s[best] { best = j; } }
        if best != i {
            s.swap(i, best);
            for r in 0..m {
                w.swap(i * m + r, best * m + r);
                qcols.swap(i * m + r, best * m + r);
            }
        }
    }
    let stol = 1.0e-15 * s[0];
    for j in 0..m {
        if s[j] > stol {
            let inv = 1.0 / s[j];
            for i in 0..m { pcols[j * m + i] = w[j * m + i] * inv; }
        } else {
            pcols[j * m..(j + 1) * m].fill(0.0);
            pcols[j * m + j] = 1.0;
        }
    }
}

fn run_svds2k() {
    let t0 = Instant::now();
    let (m, n, k, ncv) = (2000usize, 1000usize, 6usize, 34usize);
    let a = csr_from_rect_lcg(m, n, 40000, 12345);
    let atr = csr_transpose(&a);
    let tol = 1.0e-11;
    let mut seed = 42u32;
    let mut u: Vec<Vec<f64>> = (0..ncv).map(|_| vec![0.0; m]).collect();
    let mut v: Vec<Vec<f64>> = (0..ncv).map(|_| vec![0.0; n]).collect();
    let mut un: Vec<Vec<f64>> = (0..ncv).map(|_| vec![0.0; m]).collect();
    let mut vn: Vec<Vec<f64>> = (0..ncv).map(|_| vec![0.0; n]).collect();
    let mut fvec = vec![0.0f64; n];
    let mut av = vec![0.0f64; m];
    let mut atu = vec![0.0f64; n];
    let mut bcols = vec![0.0f64; ncv * ncv];
    let mut s = vec![0.0f64; ncv];
    let mut pcols = vec![0.0f64; ncv * ncv];
    let mut qcols = vec![0.0f64; ncv * ncv];
    let mut v0 = vec![0.0f64; n];
    rand_unit_ortho(&v, 0, &mut v0, &mut seed);
    v[0] = v0;
    seed = lcg_step(seed);
    let mut start = 0usize;
    for cyc in 0..500 {
        let mut beta = 0.0;
        for j in start..ncv {
            spmv(&a, &v[j], &mut av);
            let an0 = vnorm(&av);
            for i in 0..j {
                let c = bcols[j * ncv + i];
                if c != 0.0 { vaxpy(-c, &u[i], &mut av); }
            }
            mgs_dgks(&u, &mut av, j);
            let a0 = vnorm(&av);
            let du = a0 == 0.0 || a0 <= 1.0e-14 * an0;
            let alpha = if du { 0.0 } else { a0 };
            let mut uj = vec![0.0f64; m];
            if du { rand_unit_ortho(&u, j, &mut uj, &mut seed); }
            else { let inv = 1.0 / alpha; for i in 0..m { uj[i] = av[i] * inv; } }
            spmv(&atr, &uj, &mut atu);
            u[j] = uj;
            bcols[j * ncv + j] = alpha;
            let bn0 = vnorm(&atu);
            vaxpy(-alpha, &v[j], &mut atu);
            mgs_dgks(&v, &mut atu, j + 1);
            let b0 = vnorm(&atu);
            let dv = b0 == 0.0 || b0 <= 1.0e-14 * bn0;
            beta = if dv { 0.0 } else { b0 };
            seed = lcg_step(seed);
            if j == ncv - 1 {
                if dv { rand_unit_ortho(&v, ncv, &mut fvec, &mut seed); }
                else { let inv = 1.0 / beta; for i in 0..n { fvec[i] = atu[i] * inv; } }
            } else {
                let mut vnx = vec![0.0f64; n];
                if dv { rand_unit_ortho(&v, j + 1, &mut vnx, &mut seed); }
                else { let inv = 1.0 / beta; for i in 0..n { vnx[i] = atu[i] * inv; } }
                v[j + 1] = vnx;
                bcols[(j + 1) * ncv + j] = beta;
            }
            seed = lcg_step(seed);
        }
        small_svd(&bcols, ncv, &mut s, &mut pcols, &mut qcols);
        let mut nconv = 0usize;
        for i in 0..k {
            let rv = (beta * pcols[i * ncv + (ncv - 1)]).abs();
            let sc = s[i].max(1.0e-12 * s[0]);
            if rv <= tol * sc { nconv += 1; }
        }
        if nconv >= k {
            let mut h = 0i32;
            for &sv in s.iter().take(k) { h = fold6(h, sv); }
            println!("CHECK {} {:.6}", h, t0.elapsed().as_secs_f64() * 1000.0);
            return;
        }
        let min_step = ((ncv - k) / 3).max(2);
        let p_cap = (ncv - min_step).max(k);
        let p = ((ncv + k) / 2).max(k + nconv + 2).min(p_cap).max(k);
        bcols.fill(0.0);
        let reorth = (cyc & 3) == 3;
        for i in 0..p {
            let mut ui = vec![0.0f64; m];
            let mut vi = vec![0.0f64; n];
            for j in 0..ncv {
                let (pj, qj) = (pcols[i * ncv + j], qcols[i * ncv + j]);
                if pj != 0.0 { vaxpy(pj, &u[j], &mut ui); }
                if qj != 0.0 { vaxpy(qj, &v[j], &mut vi); }
            }
            let mut unrm = vnorm(&ui);
            if reorth || (unrm - 1.0).abs() > 1.0e-12 { mgs_dgks(&un, &mut ui, i); unrm = vnorm(&ui); }
            if (unrm - 1.0).abs() > 1.0e-13 { for t in &mut ui { *t /= unrm; } }
            let mut vnrm = vnorm(&vi);
            if reorth || (vnrm - 1.0).abs() > 1.0e-12 { mgs_dgks(&vn, &mut vi, i); vnrm = vnorm(&vi); }
            if (vnrm - 1.0).abs() > 1.0e-13 { for t in &mut vi { *t /= vnrm; } }
            un[i] = ui; vn[i] = vi;
            bcols[i * ncv + i] = s[i];
            bcols[p * ncv + i] = beta * pcols[i * ncv + (ncv - 1)];
        }
        let mut vp = fvec.clone();
        mgs_dgks(&vn, &mut vp, p);
        let vnrm = vnorm(&vp);
        if vnrm > 1.0e-12 { for t in &mut vp { *t /= vnrm; } }
        else { rand_unit_ortho(&vn, p, &mut vp, &mut seed); }
        vn[p] = vp;
        std::mem::swap(&mut u, &mut un);
        std::mem::swap(&mut v, &mut vn);
        start = p;
        seed = lcg_step(seed);
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() != 2 { std::process::exit(2); }
    match args[1].as_str() {
        "chol64" => run_chol64(),
        "eig10k" => run_eig10k(),
        "svds2k" => run_svds2k(),
        _ => std::process::exit(2),
    }
}
