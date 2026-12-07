// Head-to-head Rust baseline implementing the same STR R-Tree, k-NN, and planar overlay pipeline:
//   1. Bulk-loaded flat SoA STR R-Tree (fanout 16) + 2,000 box overlap queries
//   2. Best-first priority-queue exact 10-NN on the 50,000-box STR R-Tree
//   3. 2D polygon boolean overlay (union + intersection + difference) on 200 64-vertex gear pairs
// Note: uses fast binary64 orientation without input/output validation (Alien arm runs full validated API).

use std::cmp::Ordering;
use std::env;
use std::fs::File;
use std::io::Read;
use std::time::Instant;

#[inline]
fn norm0(x: f64) -> f64 {
    if x == 0.0 { 0.0 } else { x }
}

fn isqrt_ceil(n: usize) -> usize {
    if n <= 1 { return n; }
    let mut s = (n as f64).sqrt() as usize;
    while s * s < n { s += 1; }
    while s > 1 && (s - 1) * (s - 1) >= n { s -= 1; }
    s
}

#[inline]
fn id_less(keys: &[f64], a: i32, b: i32) -> bool {
    let ka = keys[a as usize];
    let kb = keys[b as usize];
    ka < kb || (ka == kb && a < b)
}

fn isort_perm(keys: &[f64], p: &mut [i32], lo: usize, hi: usize) {
    for i in (lo + 1)..hi {
        let iv = p[i];
        let kv = keys[iv as usize];
        let mut j = i;
        while j > lo {
            let pi = p[j - 1];
            let pk = keys[pi as usize];
            if kv < pk || (kv == pk && iv < pi) {
                p[j] = pi;
                j -= 1;
            } else {
                break;
            }
        }
        p[j] = iv;
    }
}

fn hsort_sift(keys: &[f64], p: &mut [i32], lo: usize, mut root: usize, sz: usize) {
    loop {
        let left = root * 2 + 1;
        if left >= sz { break; }
        let right = left + 1;
        let best = if right < sz && id_less(keys, p[lo + left], p[lo + right]) { right } else { left };
        if id_less(keys, p[lo + root], p[lo + best]) {
            p.swap(lo + root, lo + best);
            root = best;
        } else {
            break;
        }
    }
}

fn hsort_perm(keys: &[f64], p: &mut [i32], lo: usize, hi: usize) {
    let sz = hi - lo;
    if sz <= 1 { return; }
    for i in (0..(sz / 2)).rev() { hsort_sift(keys, p, lo, i, sz); }
    for end in (2..=sz).rev() {
        p.swap(lo, lo + end - 1);
        hsort_sift(keys, p, lo, 0, end - 1);
    }
}

fn qselect_perm(keys: &[f64], p: &mut [i32], mut lo: usize, mut hi: usize, target: usize, mut budget: i32) {
    while hi - lo > 24 && budget > 0 {
        let mid0 = lo + ((hi - lo) >> 1);
        let (i0, i1, i2) = (p[lo], p[mid0], p[hi - 1]);
        let pi = if id_less(keys, i0, i1) {
            if id_less(keys, i1, i2) { i1 } else if id_less(keys, i0, i2) { i2 } else { i0 }
        } else {
            if id_less(keys, i0, i2) { i0 } else if id_less(keys, i1, i2) { i2 } else { i1 }
        };
        let pk = keys[pi as usize];
        let mut i = lo;
        let mut j = hi - 1;
        loop {
            while keys[p[i] as usize] < pk || (keys[p[i] as usize] == pk && p[i] < pi) { i += 1; }
            while pk < keys[p[j] as usize] || (pk == keys[p[j] as usize] && pi < p[j]) { j -= 1; }
            if i >= j { break; }
            p.swap(i, j);
            i += 1;
            j -= 1;
        }
        let mid = j + 1;
        if target < mid { hi = mid; } else { lo = mid; }
        budget -= 1;
    }
    if hi - lo <= 24 { isort_perm(keys, p, lo, hi); } else { hsort_perm(keys, p, lo, hi); }
}

fn multiselect_perm(keys: &[f64], p: &mut [i32], lo: usize, hi: usize, chunk: usize) {
    let cnt = hi - lo;
    if cnt <= chunk { return; }
    let num_chunks = (cnt + chunk - 1) / chunk;
    let mid = lo + (num_chunks >> 1) * chunk;
    qselect_perm(keys, p, lo, hi, mid, 48);
    multiselect_perm(keys, p, lo, mid, chunk);
    multiselect_perm(keys, p, mid, hi, chunk);
}

fn count_str_nodes(mut cur: usize, fanout: usize) -> usize {
    let mut acc = 0;
    loop {
        let next = (cur + fanout - 1) / fanout;
        acc += next;
        if next <= 1 { return acc; }
        cur = next;
    }
}

struct RTree {
    n: usize,
    nn: usize,
    root: usize,
    ibox: Vec<f64>,
    ids: Vec<i32>,
    nbox: Vec<f64>,
    nmeta: Vec<i32>,
}

impl RTree {
    fn build(boxes: &[f64], n: usize) -> RTree {
        const M: usize = 16;
        let nn = count_str_nodes(n, M);
        let mut kx = vec![0.0f64; n];
        let mut ky = vec![0.0f64; n];
        let mut ids = vec![0i32; n];
        for i in 0..n {
            let b = i * 4;
            kx[i] = boxes[b] + 0.5 * (boxes[b + 2] - boxes[b]);
            ky[i] = boxes[b + 1] + 0.5 * (boxes[b + 3] - boxes[b + 1]);
            ids[i] = i as i32;
        }
        let leaf_cnt = (n + M - 1) / M;
        let slice_sz = isqrt_ceil(leaf_cnt) * M;
        multiselect_perm(&kx, &mut ids, 0, n, slice_sz);
        let mut lo = 0;
        while lo < n {
            let hi = (lo + slice_sz).min(n);
            multiselect_perm(&ky, &mut ids, lo, hi, M);
            lo = hi;
        }
        let mut ibox = vec![0.0f64; n * 4];
        for i in 0..n {
            let b = (ids[i] as usize) * 4;
            ibox[i] = norm0(boxes[b]);
            ibox[i + n] = norm0(boxes[b + 1]);
            ibox[i + 2 * n] = norm0(boxes[b + 2]);
            ibox[i + 3 * n] = norm0(boxes[b + 3]);
        }
        let mut nbox = vec![0.0f64; nn * 4];
        let mut nmeta = vec![0i32; nn * 3];

        let mut cnt = leaf_cnt;
        let mut cbox = vec![0.0f64; cnt * 4];
        let mut cmeta = vec![0i32; cnt * 3];
        let mut st = 0;
        let mut idx = 0;
        while st < n {
            let en = (st + M).min(n);
            let (mut x0, mut y0, mut x1, mut y1) = (ibox[st], ibox[st + n], ibox[st + 2 * n], ibox[st + 3 * n]);
            for i in (st + 1)..en {
                x0 = x0.min(ibox[i]);
                y0 = y0.min(ibox[i + n]);
                x1 = x1.max(ibox[i + 2 * n]);
                y1 = y1.max(ibox[i + 3 * n]);
            }
            cbox[idx] = x0; cbox[idx + cnt] = y0; cbox[idx + 2 * cnt] = x1; cbox[idx + 3 * cnt] = y1;
            cmeta[idx] = st as i32; cmeta[idx + cnt] = en as i32; cmeta[idx + 2 * cnt] = 0;
            idx += 1;
            st = en;
        }

        let mut base = 0;
        let mut lvl = 1i32;
        let root;
        loop {
            if cnt <= 1 {
                for i in 0..cnt {
                    nbox[base + i] = cbox[i];
                    nbox[base + i + nn] = cbox[i + cnt];
                    nbox[base + i + 2 * nn] = cbox[i + 2 * cnt];
                    nbox[base + i + 3 * nn] = cbox[i + 3 * cnt];
                    nmeta[base + i] = cmeta[i];
                    nmeta[base + i + nn] = cmeta[i + cnt];
                    nmeta[base + i + 2 * nn] = cmeta[i + 2 * cnt];
                }
                root = base;
                break;
            }
            let next_cnt = (cnt + M - 1) / M;
            if cnt > M {
                let mut lkx = vec![0.0f64; cnt];
                let mut lky = vec![0.0f64; cnt];
                let mut pm = vec![0i32; cnt];
                for i in 0..cnt {
                    lkx[i] = cbox[i] + 0.5 * (cbox[i + 2 * cnt] - cbox[i]);
                    lky[i] = cbox[i + cnt] + 0.5 * (cbox[i + 3 * cnt] - cbox[i + cnt]);
                    pm[i] = i as i32;
                }
                let ssz = isqrt_ceil(next_cnt) * M;
                multiselect_perm(&lkx, &mut pm, 0, cnt, ssz);
                let mut slo = 0;
                while slo < cnt {
                    let shi = (slo + ssz).min(cnt);
                    multiselect_perm(&lky, &mut pm, slo, shi, M);
                    slo = shi;
                }
                let mut obox = vec![0.0f64; cnt * 4];
                let mut ometa = vec![0i32; cnt * 3];
                for i in 0..cnt {
                    let u = pm[i] as usize;
                    obox[i] = cbox[u]; obox[i + cnt] = cbox[u + cnt];
                    obox[i + 2 * cnt] = cbox[u + 2 * cnt]; obox[i + 3 * cnt] = cbox[u + 3 * cnt];
                    ometa[i] = cmeta[u]; ometa[i + cnt] = cmeta[u + cnt]; ometa[i + 2 * cnt] = cmeta[u + 2 * cnt];
                }
                cbox = obox;
                cmeta = ometa;
            }
            for i in 0..cnt {
                nbox[base + i] = cbox[i];
                nbox[base + i + nn] = cbox[i + cnt];
                nbox[base + i + 2 * nn] = cbox[i + 2 * cnt];
                nbox[base + i + 3 * nn] = cbox[i + 3 * cnt];
                nmeta[base + i] = cmeta[i];
                nmeta[base + i + nn] = cmeta[i + cnt];
                nmeta[base + i + 2 * nn] = cmeta[i + 2 * cnt];
            }
            let mut pbox = vec![0.0f64; next_cnt * 4];
            let mut pmeta = vec![0i32; next_cnt * 3];
            let mut pst = 0;
            let mut pidx = 0;
            while pst < cnt {
                let pen = (pst + M).min(cnt);
                let (mut x0, mut y0, mut x1, mut y1) =
                    (cbox[pst], cbox[pst + cnt], cbox[pst + 2 * cnt], cbox[pst + 3 * cnt]);
                for i in (pst + 1)..pen {
                    x0 = x0.min(cbox[i]);
                    y0 = y0.min(cbox[i + cnt]);
                    x1 = x1.max(cbox[i + 2 * cnt]);
                    y1 = y1.max(cbox[i + 3 * cnt]);
                }
                pbox[pidx] = x0; pbox[pidx + next_cnt] = y0;
                pbox[pidx + 2 * next_cnt] = x1; pbox[pidx + 3 * next_cnt] = y1;
                pmeta[pidx] = (base + pst) as i32;
                pmeta[pidx + next_cnt] = (base + pen) as i32;
                pmeta[pidx + 2 * next_cnt] = lvl;
                pidx += 1;
                pst = pen;
            }
            base += cnt;
            cnt = next_cnt;
            cbox = pbox;
            cmeta = pmeta;
            lvl += 1;
        }
        RTree { n, nn, root, ibox, ids, nbox, nmeta }
    }

    fn query_box(&self, qx0: f64, qy0: f64, qx1: f64, qy1: f64, out: &mut Vec<i32>) {
        out.clear();
        let (n, nn, root) = (self.n, self.nn, self.root);
        if n == 0 || self.nbox[root] > qx1 || self.nbox[root + 2 * nn] < qx0 ||
           self.nbox[root + nn] > qy1 || self.nbox[root + 3 * nn] < qy0 { return; }
        let mut stk = [0usize; 256];
        let mut top = 1usize;
        stk[0] = root;
        while top > 0 {
            top -= 1;
            let u = stk[top];
            let st = self.nmeta[u] as usize;
            let en = self.nmeta[u + nn] as usize;
            let lv = self.nmeta[u + 2 * nn];
            if lv == 0 {
                for i in st..en {
                    if self.ibox[i] <= qx1 && self.ibox[i + 2 * n] >= qx0 &&
                       self.ibox[i + n] <= qy1 && self.ibox[i + 3 * n] >= qy0 {
                        out.push(self.ids[i]);
                    }
                }
            } else {
                for i in st..en {
                    if self.nbox[i] <= qx1 && self.nbox[i + 2 * nn] >= qx0 &&
                       self.nbox[i + nn] <= qy1 && self.nbox[i + 3 * nn] >= qy0 {
                        stk[top] = i;
                        top += 1;
                    }
                }
            }
        }
        out.sort_unstable();
    }

    fn knn(&self, qx: f64, qy: f64, k: usize, out_ids: &mut [i32], out_dists: &mut [f64], heap: &mut Vec<(f64, i32)>) -> usize {
        heap.clear();
        let (n, nn, root) = (self.n, self.nn, self.root);
        let need = k.min(n);
        if need == 0 { return 0; }
        let rd = box_dist(qx, qy, self.nbox[root], self.nbox[root + nn], self.nbox[root + 2 * nn], self.nbox[root + 3 * nn]);
        hpush(heap, rd, -1 - root as i32);
        let mut found = 0;
        while found < need && !heap.is_empty() {
            let (d, tag) = hpop(heap);
            if tag >= 0 {
                out_ids[found] = tag;
                out_dists[found] = d;
                found += 1;
            } else {
                let u = (-1 - tag) as usize;
                let st = self.nmeta[u] as usize;
                let en = self.nmeta[u + nn] as usize;
                let lv = self.nmeta[u + 2 * nn];
                if lv == 0 {
                    for i in st..en {
                        let di = box_dist(qx, qy, self.ibox[i], self.ibox[i + n], self.ibox[i + 2 * n], self.ibox[i + 3 * n]);
                        hpush(heap, di, self.ids[i]);
                    }
                } else {
                    for i in st..en {
                        let di = box_dist(qx, qy, self.nbox[i], self.nbox[i + nn], self.nbox[i + 2 * nn], self.nbox[i + 3 * nn]);
                        hpush(heap, di, -1 - i as i32);
                    }
                }
            }
        }
        found
    }
}

#[inline]
fn box_dist(qx: f64, qy: f64, x0: f64, y0: f64, x1: f64, y1: f64) -> f64 {
    let dx = if qx < x0 { x0 - qx } else if qx > x1 { qx - x1 } else { 0.0 };
    let dy = if qy < y0 { y0 - qy } else if qy > y1 { qy - y1 } else { 0.0 };
    (dx * dx + dy * dy).sqrt()
}

#[inline]
fn hless(a: (f64, i32), b: (f64, i32)) -> bool {
    a.0 < b.0 || (a.0 == b.0 && a.1 < b.1)
}

fn hpush(h: &mut Vec<(f64, i32)>, d: f64, tag: i32) {
    let mut i = h.len();
    h.push((d, tag));
    while i > 0 {
        let p = (i - 1) >> 1;
        if hless((d, tag), h[p]) { h[i] = h[p]; i = p; } else { break; }
    }
    h[i] = (d, tag);
}

fn hpop(h: &mut Vec<(f64, i32)>) -> (f64, i32) {
    let top = h[0];
    let last = h.pop().unwrap();
    let n = h.len();
    if n > 0 {
        let mut i = 0;
        loop {
            let l = i * 2 + 1;
            if l >= n { break; }
            let r = l + 1;
            let b = if r < n && hless(h[r], h[l]) { r } else { l };
            if hless(h[b], last) { h[i] = h[b]; i = b; } else { break; }
        }
        h[i] = last;
    }
    top
}

#[inline]
fn orient2d(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> i32 {
    if (ax == cx && ay == cy) || (bx == cx && by == cy) { return 0; }
    let l = (ax - cx) * (by - cy);
    let r = (ay - cy) * (bx - cx);
    let d = l - r;
    if d > 0.0 { 1 } else if d < 0.0 { -1 } else { 0 }
}

#[inline]
fn pt_strictly_on_seg(ax: f64, ay: f64, bx: f64, by: f64, px: f64, py: f64) -> bool {
    if (px == ax && py == ay) || (px == bx && py == by) { return false; }
    ax.min(bx) <= px && px <= ax.max(bx) &&
    ay.min(by) <= py && py <= ay.max(by) &&
    orient2d(ax, ay, bx, by, px, py) == 0
}

fn uf_find(uf: &mut [i32], mut x: usize) -> usize {
    while uf[x] as usize != x {
        let p = uf[x] as usize;
        uf[x] = uf[p];
        x = p;
    }
    x
}

#[inline]
fn v_less(vx: &[f64], vy: &[f64], a: usize, b: usize) -> bool {
    vx[a] < vx[b] || (vx[a] == vx[b] && vy[a] < vy[b])
}

#[inline]
fn vec_half(dx: f64, dy: f64) -> i32 {
    if dy > 0.0 || (dy == 0.0 && dx > 0.0) { 0 } else { 1 }
}

#[inline]
fn angle_ccw_less(vx: &[f64], vy: &[f64], v: usize, a: usize, b: usize) -> bool {
    let ha = vec_half(vx[a] - vx[v], vy[a] - vy[v]);
    let hb = vec_half(vx[b] - vx[v], vy[b] - vy[v]);
    if ha != hb { return ha < hb; }
    orient2d(vx[v], vy[v], vx[a], vy[a], vx[b], vy[b]) > 0
}

fn ring_signed_area(rx: &[f64], ry: &[f64]) -> f64 {
    let n = rx.len();
    if n < 3 { return 0.0; }
    let (x0, y0) = (rx[0], ry[0]);
    let mut acc = 0.0;
    for i in 0..n {
        let j = if i + 1 == n { 0 } else { i + 1 };
        acc += (rx[i] - x0) * (ry[j] - y0) - (rx[j] - x0) * (ry[i] - y0);
    }
    0.5 * acc
}

fn poly_bool_pair(ca: &[f64], na: usize, cb: &[f64], nb: usize, op: i32) -> (i64, f64) {
    let e_cnt = na + nb;
    let mut ax = vec![0.0; e_cnt];
    let mut ay = vec![0.0; e_cnt];
    let mut bx = vec![0.0; e_cnt];
    let mut by = vec![0.0; e_cnt];
    let mut xmins = vec![0.0; e_cnt];
    let mut ymins = vec![0.0; e_cnt];
    let mut epoly = vec![0i32; e_cnt];
    let mut ordx = vec![0i32; e_cnt];
    let mut ordy = vec![0i32; e_cnt];
    for i in 0..na {
        let j = if i + 1 == na { 0 } else { i + 1 };
        ax[i] = ca[2 * i]; ay[i] = ca[2 * i + 1];
        bx[i] = ca[2 * j]; by[i] = ca[2 * j + 1];
        xmins[i] = ax[i].min(bx[i]); ymins[i] = ay[i].min(by[i]);
        epoly[i] = 0; ordx[i] = i as i32; ordy[i] = i as i32;
    }
    for i in 0..nb {
        let j = if i + 1 == nb { 0 } else { i + 1 };
        let e = na + i;
        ax[e] = cb[2 * i]; ay[e] = cb[2 * i + 1];
        bx[e] = cb[2 * j]; by[e] = cb[2 * j + 1];
        xmins[e] = ax[e].min(bx[e]); ymins[e] = ay[e].min(by[e]);
        epoly[e] = 1; ordx[e] = e as i32; ordy[e] = e as i32;
    }
    isort_perm(&xmins, &mut ordx, 0, e_cnt);
    isort_perm(&ymins, &mut ordy, 0, e_cnt);
    let mut pmaxx = vec![0.0; e_cnt];
    let mut pmaxy = vec![0.0; e_cnt];
    for i in 0..e_cnt {
        let e = ordx[i] as usize;
        let mx = ax[e].max(bx[e]);
        pmaxx[i] = if i == 0 || mx > pmaxx[i - 1] { mx } else { pmaxx[i - 1] };
        let ey = ordy[i] as usize;
        let my = ay[ey].max(by[ey]);
        pmaxy[i] = if i == 0 || my > pmaxy[i - 1] { my } else { pmaxy[i - 1] };
    }

    let mut pairs: Vec<(i32, i32)> = Vec::with_capacity(256);
    let mut ncross = 0usize;
    for si in 0..e_cnt {
        let e = ordx[si] as usize;
        let (exmax, eymin, eymax) = (ax[e].max(bx[e]), ay[e].min(by[e]), ay[e].max(by[e]));
        for sj in (si + 1)..e_cnt {
            let f = ordx[sj] as usize;
            if xmins[f] > exmax { break; }
            if epoly[e] == epoly[f] { continue; }
            if ymins[f] > eymax || ay[f].max(by[f]) < eymin { continue; }
            let o1 = orient2d(ax[e], ay[e], bx[e], by[e], ax[f], ay[f]);
            let o2 = orient2d(ax[e], ay[e], bx[e], by[e], bx[f], by[f]);
            let o3 = orient2d(ax[f], ay[f], bx[f], by[f], ax[e], ay[e]);
            let o4 = orient2d(ax[f], ay[f], bx[f], by[f], bx[e], by[e]);
            if o1 * o2 < 0 && o3 * o4 < 0 {
                pairs.push((e as i32, f as i32));
                ncross += 1;
            } else if (o1 == 0 && pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f])) ||
                      (o2 == 0 && pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], bx[f], by[f])) ||
                      (o3 == 0 && pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e])) ||
                      (o4 == 0 && pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], bx[e], by[e])) {
                pairs.push((e as i32, -1 - f as i32));
            }
        }
    }

    let v_cnt = 2 * e_cnt + ncross;
    let mut vx = vec![0.0; v_cnt];
    let mut vy = vec![0.0; v_cnt];
    for i in 0..e_cnt {
        vx[2 * i] = ax[i]; vy[2 * i] = ay[i];
        vx[2 * i + 1] = bx[i]; vy[2 * i + 1] = by[i];
    }
    let mut splits: Vec<(usize, usize)> = Vec::with_capacity(2 * e_cnt + 2 * ncross + 32);
    for i in 0..e_cnt {
        splits.push((i, 2 * i));
        splits.push((i, 2 * i + 1));
    }
    let mut vid = 2 * e_cnt;
    for &(eu, fraw) in &pairs {
        let e = eu as usize;
        if fraw >= 0 {
            let f = fraw as usize;
            let (dx1, dy1) = (bx[e] - ax[e], by[e] - ay[e]);
            let (dx2, dy2) = (bx[f] - ax[f], by[f] - ay[f]);
            let det = dx1 * dy2 - dy1 * dx2;
            let te = (((ax[f] - ax[e]) * dy2 - (ay[f] - ay[e]) * dx2) / det).clamp(0.0, 1.0);
            vx[vid] = norm0(if ax[e] == bx[e] { ax[e] } else if ax[f] == bx[f] { ax[f] } else { ax[e] + te * dx1 });
            vy[vid] = norm0(if ay[e] == by[e] { ay[e] } else if ay[f] == by[f] { ay[f] } else { ay[e] + te * dy1 });
            splits.push((e, vid));
            splits.push((f, vid));
            vid += 1;
        } else {
            let f = (-1 - fraw) as usize;
            if pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], ax[f], ay[f]) { splits.push((e, 2 * f)); }
            if pt_strictly_on_seg(ax[e], ay[e], bx[e], by[e], bx[f], by[f]) { splits.push((e, 2 * f + 1)); }
            if pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], ax[e], ay[e]) { splits.push((f, 2 * e)); }
            if pt_strictly_on_seg(ax[f], ay[f], bx[f], by[f], bx[e], by[e]) { splits.push((f, 2 * e + 1)); }
        }
    }

    let mut vord: Vec<i32> = (0..v_cnt as i32).collect();
    let mut uf: Vec<i32> = (0..v_cnt as i32).collect();
    if v_cnt <= 24 { isort_perm(&vx, &mut vord, 0, v_cnt); } else { hsort_perm(&vx, &mut vord, 0, v_cnt); }
    for i in 0..v_cnt {
        let va = vord[i] as usize;
        let (x, y) = (vx[va], vy[va]);
        let tx = 1.0e-12 * x.abs().max(1.0);
        let ty = 1.0e-12 * y.abs().max(1.0);
        for j in (i + 1)..v_cnt {
            let vb = vord[j] as usize;
            if vx[vb] - x > tx { break; }
            if (vy[vb] - y).abs() <= ty {
                let ra = uf_find(&mut uf, va);
                let rb = uf_find(&mut uf, vb);
                if ra != rb {
                    if ra < rb { uf[rb] = ra as i32; } else { uf[ra] = rb as i32; }
                }
            }
        }
    }
    for i in 0..v_cnt { let r = uf_find(&mut uf, i); uf[i] = r as i32; }

    let mut offs = vec![0usize; e_cnt + 1];
    for &(e, _) in &splits { offs[e + 1] += 1; }
    for i in 0..e_cnt { offs[i + 1] += offs[i]; }
    let mut curs = offs.clone();
    let mut buckets = vec![0usize; splits.len()];
    for &(e, v) in &splits {
        buckets[curs[e]] = uf[v] as usize;
        curs[e] += 1;
    }

    let mut raw: Vec<(usize, usize, i32, i32, usize)> = Vec::with_capacity(splits.len());
    for e in 0..e_cnt {
        let (lo, hi) = (offs[e], offs[e + 1]);
        let fwd = ax[e] < bx[e] || (ax[e] == bx[e] && ay[e] < by[e]);
        for i in (lo + 1)..hi {
            let val = buckets[i];
            let mut j = i;
            while j > lo {
                let prev = buckets[j - 1];
                let less = if fwd { v_less(&vx, &vy, val, prev) } else { v_less(&vx, &vy, prev, val) };
                if less { buckets[j] = prev; j -= 1; } else { break; }
            }
            buckets[j] = val;
        }
        for i in lo..(hi.saturating_sub(1)) {
            let (u, v) = (buckets[i], buckets[i + 1]);
            if u == v { continue; }
            let lt = v_less(&vx, &vy, u, v);
            let (cu, cv, dir) = if lt { (u, v, 1) } else { (v, u, -1) };
            let p = epoly[e];
            raw.push((cu, cv, if p == 0 { dir } else { 0 }, if p == 1 { dir } else { 0 }, e));
        }
    }
    raw.sort_unstable_by(|a, b| match a.0.cmp(&b.0) {
        Ordering::Equal => a.1.cmp(&b.1),
        o => o,
    });

    let mut msegs: Vec<(usize, usize, i32, i32, usize)> = Vec::with_capacity(raw.len());
    let mut i = 0;
    while i < raw.len() {
        let (cu, cv, mut d_a, mut d_b, oe) = raw[i];
        let mut j = i + 1;
        while j < raw.len() && raw[j].0 == cu && raw[j].1 == cv {
            d_a += raw[j].2;
            d_b += raw[j].3;
            j += 1;
        }
        if d_a != 0 || d_b != 0 { msegs.push((cu, cv, d_a, d_b, oe)); }
        i = j;
    }

    let mut oute: Vec<(usize, usize)> = Vec::with_capacity(msegs.len());
    for &(cu, cv, d_a, d_b, oe) in &msegs {
        let (ux, uy, wx, wy) = (vx[cu], vy[cu], vx[cv], vy[cv]);
        let (mx, my) = (ux + 0.5 * (wx - ux), uy + 0.5 * (wy - uy));
        let (w_al, w_bl, w_ar, w_br);
        if ux == wx {
            let mut lo = 0;
            let mut hi = e_cnt;
            let tgt = my + 1.0e-12;
            while lo < hi { let md = (lo + hi) >> 1; if ymins[ordy[md] as usize] <= tgt { lo = md + 1; } else { hi = md; } }
            let (mut wa, mut wb) = (0, 0);
            let mut k = lo;
            while k > 0 {
                k -= 1;
                if pmaxy[k] <= my - 1.0e-12 { break; }
                let f = ordy[k] as usize;
                if f == oe { continue; }
                let up = ay[f] < by[f];
                let (ly, uy0) = if up { (ay[f], by[f]) } else { (by[f], ay[f]) };
                if ly == uy0 || my < ly || my >= uy0 { continue; }
                let (lx, ux0) = if up { (ax[f], bx[f]) } else { (bx[f], ax[f]) };
                if orient2d(lx, ly, ux0, uy0, mx, my) < 0 {
                    let dw = if up { -1 } else { 1 };
                    if epoly[f] == 0 { wa += dw; } else { wb += dw; }
                }
            }
            w_al = wa; w_bl = wb; w_ar = wa - d_a; w_br = wb - d_b;
        } else {
            let mut lo = 0;
            let mut hi = e_cnt;
            let tgt = mx + 1.0e-12;
            while lo < hi { let md = (lo + hi) >> 1; if xmins[ordx[md] as usize] <= tgt { lo = md + 1; } else { hi = md; } }
            let (mut wa, mut wb) = (0, 0);
            let mut k = lo;
            while k > 0 {
                k -= 1;
                if pmaxx[k] <= mx - 1.0e-12 { break; }
                let f = ordx[k] as usize;
                if f == oe { continue; }
                let l2r = ax[f] < bx[f];
                let (lx, rx) = if l2r { (ax[f], bx[f]) } else { (bx[f], ax[f]) };
                if lx == rx || mx < lx || mx >= rx { continue; }
                let (ly, ry) = if l2r { (ay[f], by[f]) } else { (by[f], ay[f]) };
                if ly.min(ry) > my { continue; }
                let below = ly.max(ry) < my || orient2d(lx, ly, rx, ry, mx, my) > 0;
                if below {
                    let dw = if l2r { 1 } else { -1 };
                    if epoly[f] == 0 { wa += dw; } else { wb += dw; }
                }
            }
            w_ar = wa; w_br = wb; w_al = wa + d_a; w_bl = wb + d_b;
        }
        let (in_al, in_bl, in_ar, in_br) = (w_al != 0, w_bl != 0, w_ar != 0, w_br != 0);
        let out_l = match op { 0 => in_al || in_bl, 1 => in_al && in_bl, _ => in_al && !in_bl };
        let out_r = match op { 0 => in_ar || in_br, 1 => in_ar && in_br, _ => in_ar && !in_br };
        if out_l && !out_r { oute.push((cu, cv)); }
        else if !out_l && out_r { oute.push((cv, cu)); }
    }

    let ocnt = oute.len();
    if ocnt == 0 { return (0, 0.0); }
    let mut head = vec![0usize; v_cnt + 1];
    for &(u, _) in &oute { head[u + 1] += 1; }
    for v in 0..v_cnt { head[v + 1] += head[v]; }
    let mut acur = head.clone();
    let mut adj = vec![0usize; ocnt];
    for (idx, &(u, _)) in oute.iter().enumerate() { adj[acur[u]] = idx; acur[u] += 1; }
    for v in 0..v_cnt {
        let (lo, hi) = (head[v], head[v + 1]);
        if hi - lo > 1 {
            for k in (lo + 1)..hi {
                let ev = adj[k];
                let mut j = k;
                while j > lo && angle_ccw_less(&vx, &vy, v, oute[ev].1, oute[adj[j - 1]].1) {
                    adj[j] = adj[j - 1];
                    j -= 1;
                }
                adj[j] = ev;
            }
        }
    }

    let mut used = vec![0u8; ocnt];
    let mut stk = vec![0usize; ocnt + 2];
    let mut sprev = vec![0usize; ocnt + 2];
    let mut instk = vec![-1i32; v_cnt];
    let mut rx = Vec::with_capacity(ocnt + 2);
    let mut ry = Vec::with_capacity(ocnt + 2);
    let mut rings = 0i64;
    let mut area = 0.0f64;

    for e0 in 0..ocnt {
        if used[e0] != 0 { continue; }
        let u0 = oute[e0].0;
        let mut top = 1usize;
        let mut cur_e: isize = e0 as isize;
        stk[0] = u0; sprev[0] = 0; instk[u0] = 0;
        while cur_e >= 0 {
            let ce = cur_e as usize;
            let (mut u, v) = oute[ce];
            used[ce] = 1;
            let pos = instk[v];
            if pos >= 0 {
                let p = pos as usize;
                let cnt = top - p;
                if cnt >= 3 {
                    rx.clear(); ry.clear();
                    for k in 0..cnt { rx.push(vx[stk[p + k]]); ry.push(vy[stk[p + k]]); }
                    let a = ring_signed_area(&rx, &ry);
                    if a != 0.0 { rings += 1; area += a; }
                }
                if p == 0 {
                    for k in 0..top { instk[stk[k]] = -1; }
                    break;
                }
                for k in (p + 1)..top { instk[stk[k]] = -1; }
                top = p + 1;
                u = sprev[p];
            } else {
                stk[top] = v; sprev[top] = u; instk[v] = top as i32; top += 1;
            }
            let (lo, hi) = (head[v], head[v + 1]);
            let deg = hi - lo;
            cur_e = -1;
            if deg == 1 {
                if used[adj[lo]] == 0 { cur_e = adj[lo] as isize; }
            } else if deg > 1 {
                let mut bpos = lo;
                while bpos < hi && !angle_ccw_less(&vx, &vy, v, u, oute[adj[bpos]].1) { bpos += 1; }
                let mut idx = if bpos == lo { deg - 1 } else { bpos - lo - 1 };
                for _ in 0..deg {
                    let cand = adj[lo + idx];
                    if used[cand] == 0 { cur_e = cand as isize; break; }
                    idx = if idx == 0 { deg - 1 } else { idx - 1 };
                }
            }
            if cur_e < 0 { for k in 0..top { instk[stk[k]] = -1; } }
        }
    }
    (rings, area)
}

fn main() {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 { std::process::exit(2); }
    let mut f = File::open(&args[1]).expect("open fixture");
    let mut raw = Vec::with_capacity(263200 * 8);
    f.read_to_end(&mut raw).expect("read fixture");
    assert_eq!(raw.len(), 263200 * 8);
    let mut data = vec![0.0f64; 263200];
    for i in 0..263200 {
        let b: [u8; 8] = raw[i * 8..i * 8 + 8].try_into().unwrap();
        data[i] = f64::from_le_bytes(b);
    }
    let boxes = &data[0..200000];
    let qboxes = &data[200000..208000];
    let qpts = &data[208000..212000];
    let gears = &data[212000..263200];

    let t0 = Instant::now();
    let tr = RTree::build(boxes, 50000);
    let mut qbuf = Vec::with_capacity(128);
    let mut bhits = 0i64;
    let mut bhash = 0i64;
    for q in 0..2000 {
        let b = q * 4;
        tr.query_box(qboxes[b], qboxes[b + 1], qboxes[b + 2], qboxes[b + 3], &mut qbuf);
        bhits += qbuf.len() as i64;
        for &id in &qbuf {
            bhash = (bhash * 131 + ((q as i64 + 1) * 17) + id as i64) & 2147483647;
        }
    }
    let d1 = t0.elapsed().as_nanos();

    let t1 = Instant::now();
    let mut heap = Vec::with_capacity(256);
    let mut kids = [0i32; 10];
    let mut kdists = [0.0f64; 10];
    let mut khash = 0i64;
    let mut kdsum = 0.0f64;
    for q in 0..2000 {
        let m = tr.knn(qpts[2 * q], qpts[2 * q + 1], 10, &mut kids, &mut kdists, &mut heap);
        for i in 0..m {
            khash = (khash * 131 + 1 + kids[i] as i64) & 2147483647;
            kdsum += kdists[i];
        }
    }
    let d2 = t1.elapsed().as_nanos();

    let t2 = Instant::now();
    let mut brings = 0i64;
    let mut basum = 0.0f64;
    for i in 0..200 {
        let off = i * 256;
        let ca = &gears[off..off + 128];
        let cb = &gears[off + 128..off + 256];
        let u = poly_bool_pair(ca, 64, cb, 64, 0);
        let inter = poly_bool_pair(ca, 64, cb, 64, 1);
        let diff = poly_bool_pair(ca, 64, cb, 64, 2);
        brings += u.0 + inter.0 + diff.0;
        basum += u.1 + inter.1 + diff.1;
    }
    let d3 = t2.elapsed().as_nanos();

    let kq = (kdsum * 10000.0 + 0.5) as i64;
    let bq = (basum * 10000.0 + 0.5) as i64;
    println!("{} {} {} {}:{} {}:{} {}:{}", d1, d2, d3, bhits, bhash, khash, kq, brings, bq);
}
