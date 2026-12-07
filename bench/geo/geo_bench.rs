// bench/geo/geo_bench.rs -- Rust arm of the exp.geo cross-language benchmark (see bench/geo/run.aln).
// Same data, algorithms and RESULT line as bench/geo/geo_bench.c.  Build: rustc -O -o geo_bench_rs geo_bench.rs
use std::time::Instant;

fn lcg(s: u64) -> u64 { (s.wrapping_mul(25214903917).wrapping_add(11)) & ((1u64 << 48) - 1) }
fn u01(s: u64) -> f64 { (s >> 16) as f64 / 4294967296.0 }
fn gen_points(n: usize, mut s: u64) -> Vec<f64> {
    let mut v = vec![0.0; 2 * n];
    for x in v.iter_mut() { s = lcg(s); *x = 1000.0 * u01(s); }
    v
}

// ------------------------------------------------------------------ exact predicates
const SPLITTER: f64 = 134217729.0;
fn two_sum(a: f64, b: f64) -> (f64, f64) { let s = a + b; let bv = s - a; let av = s - bv; (s, (a - av) + (b - bv)) }
fn split(a: f64) -> (f64, f64) { let c = SPLITTER * a; let ab = c - a; let hi = c - ab; (hi, a - hi) }
fn two_prod(a: f64, b: f64) -> (f64, f64) {
    let p = a * b; let (ah, al) = split(a); let (bh, bl) = split(b);
    let e1 = p - ah * bh; let e2 = e1 - al * bh; let e3 = e2 - ah * bl;
    (p, al * bl - e3)
}
fn grow(e: &[f64], b: f64) -> Vec<f64> {
    let mut h = Vec::with_capacity(e.len() + 1); let mut q = b;
    for &x in e { let (s, t) = two_sum(q, x); q = s; if t != 0.0 { h.push(t); } }
    if q != 0.0 || h.is_empty() { h.push(q); }
    h
}
fn exp_sum(e: &[f64], f: &[f64]) -> Vec<f64> { let mut h = e.to_vec(); for &x in f { h = grow(&h, x); } h }
fn exp_scale(e: &[f64], b: f64) -> Vec<f64> {
    let mut h = vec![0.0];
    for &x in e { let (p, q) = two_prod(x, b); h = grow(&h, q); h = grow(&h, p); }
    h
}
fn exp_sign(e: &[f64]) -> i32 { for &x in e.iter().rev() { if x != 0.0 { return if x > 0.0 { 1 } else { -1 }; } } 0 }
fn orient_exact(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> i32 {
    let terms = [two_prod(ax, by), two_prod(-ax, cy), two_prod(-cx, by), two_prod(-ay, bx), two_prod(ay, cx), two_prod(cy, bx)];
    let mut h = vec![0.0];
    for (p, q) in terms { h = grow(&h, p); h = grow(&h, q); }
    exp_sign(&h)
}
fn minor2(ax: f64, ay: f64, bx: f64, by: f64) -> Vec<f64> {
    let (p, q) = two_prod(ax, by); let (r, s) = two_prod(-bx, ay);
    let mut h = vec![0.0];
    for x in [p, q, r, s] { h = grow(&h, x); }
    h
}
fn lift_term(m: &[f64], x: f64, y: f64, sgn: f64) -> Vec<f64> {
    let a = exp_scale(&exp_scale(m, x), sgn * x); let b = exp_scale(&exp_scale(m, y), sgn * y);
    exp_sum(&a, &b)
}
fn incircle_exact(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64, dx: f64, dy: f64) -> i32 {
    let ab = minor2(ax, ay, bx, by); let bc = minor2(bx, by, cx, cy); let cd = minor2(cx, cy, dx, dy);
    let da = minor2(dx, dy, ax, ay); let mut ac = minor2(ax, ay, cx, cy); let mut bd = minor2(bx, by, dx, dy);
    let cda = exp_sum(&exp_sum(&cd, &da), &ac); let dab = exp_sum(&exp_sum(&da, &ab), &bd);
    for x in bd.iter_mut() { *x = -*x; }
    for x in ac.iter_mut() { *x = -*x; }
    let abc = exp_sum(&exp_sum(&ab, &bc), &ac); let bcd = exp_sum(&exp_sum(&bc, &cd), &bd);
    let a = lift_term(&bcd, ax, ay, 1.0); let b = lift_term(&cda, bx, by, -1.0);
    let c = lift_term(&dab, cx, cy, 1.0); let d = lift_term(&abc, dx, dy, -1.0);
    exp_sign(&exp_sum(&exp_sum(&a, &b), &exp_sum(&c, &d)))
}
fn orient_fast(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> i32 {
    let l = (ax - cx) * (by - cy); let r = (ay - cy) * (bx - cx); let det = l - r;
    if l > 0.0 {
        if r > 0.0 { let b = 3.3306690738754716e-16 * (l + r); return if det > b { 1 } else if det < -b { -1 } else { 2 }; }
        return if r == r { 1 } else { 2 };
    }
    if l < 0.0 {
        if r < 0.0 { let b = 3.3306690738754716e-16 * -(l + r); return if det > b { 1 } else if det < -b { -1 } else { 2 }; }
        return if r == r { -1 } else { 2 };
    }
    if det > 0.0 { 1 } else if det < 0.0 { -1 } else if det == det { 0 } else { 2 }
}
fn orient(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> i32 {
    let s = orient_fast(ax, ay, bx, by, cx, cy);
    if s == 2 { orient_exact(ax, ay, bx, by, cx, cy) } else { s }
}

// ------------------------------------------------------------------ bucket sort of (k1, k2, id)
#[derive(Clone, Copy)]
struct Trip { k1: f64, k2: f64, id: i32 }
#[inline] fn trip_lt(a: &Trip, b: &Trip) -> bool {
    if a.k1 != b.k1 { return a.k1 < b.k1; }
    if a.k2 != b.k2 { return a.k2 < b.k2; }
    a.id < b.id
}
fn ins_sort(t: &mut [Trip]) {
    for i in 1..t.len() {
        let x = t[i]; let mut j = i;
        while j > 0 && trip_lt(&x, &t[j - 1]) { t[j] = t[j - 1]; j -= 1; }
        t[j] = x;
    }
}
fn merge_sort(t: &mut [Trip], tmp: &mut [Trip]) {
    let n = t.len();
    if n <= 16 { ins_sort(t); return; }
    let mid = n / 2;
    { let (l, r) = t.split_at_mut(mid); let (tl, tr) = tmp.split_at_mut(mid); merge_sort(l, tl); merge_sort(r, tr); }
    let (mut i, mut j, mut k) = (0, mid, 0);
    while i < mid && j < n { if trip_lt(&t[j], &t[i]) { tmp[k] = t[j]; j += 1; } else { tmp[k] = t[i]; i += 1; } k += 1; }
    while i < mid { tmp[k] = t[i]; i += 1; k += 1; }
    while j < n { tmp[k] = t[j]; j += 1; k += 1; }
    t.copy_from_slice(&tmp[..n]);
}
fn sort_trips(t: &mut Vec<Trip>) {
    let n = t.len();
    if n < 64 { let mut tmp = t.clone(); merge_sort(t, &mut tmp); return; }
    let (mut lo, mut hi) = (t[0].k1, t[0].k1);
    for x in t.iter() { if x.k1 < lo { lo = x.k1; } else if x.k1 > hi { hi = x.k1; } }
    let nb = if n / 2 < 1048576 { n / 2 } else { 1048576 };
    let span = hi - lo; let scale = if span > 0.0 { nb as f64 / span } else { 0.0 };
    let mut bk = vec![0usize; n]; let mut st = vec![0usize; nb + 1];
    for (i, x) in t.iter().enumerate() {
        let v = (x.k1 - lo) * scale;
        let b = if !(v > 0.0) { 0 } else if !(v < nb as f64) { nb - 1 } else { v as usize };
        bk[i] = b; st[b + 1] += 1;
    }
    for b in 1..=nb { st[b] += st[b - 1]; }
    let mut cur = st.clone();
    let mut out = vec![Trip { k1: 0.0, k2: 0.0, id: 0 }; n];
    for i in 0..n { out[cur[bk[i]]] = t[i]; cur[bk[i]] += 1; }
    let mut tmp = vec![Trip { k1: 0.0, k2: 0.0, id: 0 }; n];
    for b in 0..nb {
        let (s, e) = (st[b], st[b + 1]);
        if e - s <= 1 { continue; }
        if e - s <= 48 { ins_sort(&mut out[s..e]); } else { merge_sort(&mut out[s..e], &mut tmp[s..e]); }
    }
    *t = out;
}

// ------------------------------------------------------------------ STR R-tree
struct RTree { n: usize, leaves: usize, height: usize, nbox: Vec<f64>, nchild: Vec<i32>, ebox: Vec<f64>, ids: Vec<i32> }
fn isqrt_ceil(n: usize) -> usize {
    let r = (n as f64).sqrt() as usize;
    if r * r < n { r + 1 } else if r > 1 && (r - 1) * (r - 1) >= n { r - 1 } else { r }
}
fn str_order(b: &[f64], m: usize, f: usize) -> Vec<i32> {
    let p = (m + f - 1) / f; let width = isqrt_ceil(p) * f;
    let mut t: Vec<Trip> = (0..m).map(|i| Trip { k1: 0.5 * (b[4 * i] + b[4 * i + 2]), k2: 0.5 * (b[4 * i + 1] + b[4 * i + 3]), id: i as i32 }).collect();
    sort_trips(&mut t);
    let xord: Vec<i32> = t.iter().map(|x| x.id).collect();
    let mut ord = vec![0i32; m];
    let mut s = 0;
    while s < m {
        let cnt = if s + width < m { width } else { m - s };
        let mut u: Vec<Trip> = (0..cnt).map(|k| { let i = xord[s + k] as usize;
            Trip { k1: 0.5 * (b[4 * i + 1] + b[4 * i + 3]), k2: 0.5 * (b[4 * i] + b[4 * i + 2]), id: i as i32 } }).collect();
        sort_trips(&mut u);
        for k in 0..cnt { ord[s + k] = u[k].id; }
        s += width;
    }
    ord
}
fn union_groups(b: &[f64], m: usize, f: usize) -> Vec<f64> {
    let np = (m + f - 1) / f; let mut out = vec![0.0; 4 * np];
    for j in 0..np {
        let lo = j * f; let hi = if lo + f < m { lo + f } else { m };
        let (mut x0, mut y0, mut x1, mut y1) = (b[4 * lo], b[4 * lo + 1], b[4 * lo + 2], b[4 * lo + 3]);
        for i in lo + 1..hi {
            if b[4 * i] < x0 { x0 = b[4 * i]; }
            if b[4 * i + 1] < y0 { y0 = b[4 * i + 1]; }
            if b[4 * i + 2] > x1 { x1 = b[4 * i + 2]; }
            if b[4 * i + 3] > y1 { y1 = b[4 * i + 3]; }
        }
        out[4 * j] = x0; out[4 * j + 1] = y0; out[4 * j + 2] = x1; out[4 * j + 3] = y1;
    }
    out
}
fn group_ranges(m: usize, f: usize, base: usize) -> Vec<i32> {
    let np = (m + f - 1) / f; let mut out = vec![0i32; 2 * np];
    for j in 0..np { out[2 * j] = (base + j * f) as i32; out[2 * j + 1] = (base + if j * f + f < m { j * f + f } else { m }) as i32; }
    out
}
fn rtree_build(boxes: &[f64], f: usize) -> RTree {
    let n = boxes.len() / 4;
    let ord = str_order(boxes, n, f);
    let mut ebox = vec![0.0; 4 * n];
    for k in 0..n { let o = 4 * ord[k] as usize; ebox[4 * k..4 * k + 4].copy_from_slice(&boxes[o..o + 4]); }
    let nl = (n + f - 1) / f;
    let mut b = union_groups(&ebox, n, f); let mut c = group_ranges(n, f, 0);
    let (mut nbox, mut nchild) = (Vec::new(), Vec::new());
    let (mut m, mut base, mut height) = (nl, 0, 0);
    while m > 1 {
        let o = str_order(&b, m, f);
        let start = nbox.len() / 4;
        for k in 0..m { let i = o[k] as usize; nbox.extend_from_slice(&b[4 * i..4 * i + 4]); nchild.push(c[2 * i]); nchild.push(c[2 * i + 1]); }
        let ub = union_groups(&nbox[4 * start..], m, f); let uc = group_ranges(m, f, base);
        b = ub; c = uc; base += m; m = (m + f - 1) / f; height += 1;
    }
    nbox.extend_from_slice(&b); nchild.extend_from_slice(&c); height += 1;
    RTree { n, leaves: nl, height, nbox, nchild, ebox, ids: ord }
}
#[inline] fn box_hit(b: &[f64], x0: f64, y0: f64, x1: f64, y1: f64) -> bool { !(b[0] > x1) && !(b[2] < x0) && !(b[1] > y1) && !(b[3] < y0) }
fn rtree_query_bbox(t: &RTree, x0: f64, y0: f64, x1: f64, y1: f64, out: &mut Vec<i32>, stack: &mut Vec<usize>) {
    out.clear(); stack.clear();
    let nodes = t.nchild.len() / 2;
    if nodes == 0 { return; }
    let root = nodes - 1;
    if !box_hit(&t.nbox[4 * root..], x0, y0, x1, y1) { return; }
    stack.push(root);
    while let Some(node) = stack.pop() {
        let (lo, hi) = (t.nchild[2 * node] as usize, t.nchild[2 * node + 1] as usize);
        if node < t.leaves {
            for k in lo..hi { if box_hit(&t.ebox[4 * k..], x0, y0, x1, y1) { out.push(t.ids[k]); } }
        } else {
            for k in lo..hi { if box_hit(&t.nbox[4 * k..], x0, y0, x1, y1) { stack.push(k); } }
        }
    }
}
#[inline] fn box_mindist2(b: &[f64], px: f64, py: f64) -> f64 {
    let a = b[0] - px; let c = px - b[2]; let d = b[1] - py; let e = py - b[3];
    let dx = (if a > 0.0 { a } else { 0.0 }) + (if c > 0.0 { c } else { 0.0 });
    let dy = (if d > 0.0 { d } else { 0.0 }) + (if e > 0.0 { e } else { 0.0 });
    dx * dx + dy * dy
}
#[derive(Clone, Copy)]
struct HItem { d: f64, kind: i32, id: i32 }
#[inline] fn h_lt(a: &HItem, b: &HItem) -> bool {
    if a.d != b.d { return a.d < b.d; }
    if a.kind != b.kind { return a.kind < b.kind; }
    a.id < b.id
}
fn h_push(h: &mut Vec<HItem>, x: HItem) {
    h.push(x); let mut i = h.len() - 1;
    while i > 1 && h_lt(&h[i], &h[i / 2]) { h.swap(i, i / 2); i /= 2; }
}
fn h_pop(h: &mut Vec<HItem>) -> HItem {
    let top = h[1]; let last = h.pop().unwrap();
    let n = h.len() - 1;
    if n >= 1 {
        h[1] = last; let mut i = 1;
        loop {
            let l = 2 * i; let r = l + 1; let mut m = i;
            if l <= n && h_lt(&h[l], &h[m]) { m = l; }
            if r <= n && h_lt(&h[r], &h[m]) { m = r; }
            if m == i { break; }
            h.swap(i, m); i = m;
        }
    }
    top
}
fn rtree_knn(t: &RTree, x: f64, y: f64, k: usize, out: &mut Vec<i32>) {
    out.clear();
    let k = if k > t.n { t.n } else { k };
    let nodes = t.nchild.len() / 2;
    if k == 0 || nodes == 0 { return; }
    let mut h: Vec<HItem> = Vec::with_capacity(64);
    h.push(HItem { d: 0.0, kind: 0, id: 0 });
    let root = nodes - 1;
    h_push(&mut h, HItem { d: box_mindist2(&t.nbox[4 * root..], x, y), kind: 0, id: root as i32 });
    while out.len() < k && h.len() > 1 {
        let it = h_pop(&mut h);
        if it.kind == 1 { out.push(it.id); continue; }
        let node = it.id as usize; let (lo, hi) = (t.nchild[2 * node] as usize, t.nchild[2 * node + 1] as usize);
        if node < t.leaves {
            for e in lo..hi { h_push(&mut h, HItem { d: box_mindist2(&t.ebox[4 * e..], x, y), kind: 1, id: t.ids[e] }); }
        } else {
            for e in lo..hi { h_push(&mut h, HItem { d: box_mindist2(&t.nbox[4 * e..], x, y), kind: 0, id: e as i32 }); }
        }
    }
}
fn bench_rtree() {
    let n = 200000; let mut boxes = vec![0.0; 4 * n]; let mut s = 1u64;
    for i in 0..n {
        let s1 = lcg(s); let s2 = lcg(s1); let s3 = lcg(s2); let s4 = lcg(s3);
        let (x, y, w, h) = (1000.0 * u01(s1), 1000.0 * u01(s2), 2.0 * u01(s3), 2.0 * u01(s4));
        boxes[4 * i] = x; boxes[4 * i + 1] = y; boxes[4 * i + 2] = x + w; boxes[4 * i + 3] = y + h; s = s4;
    }
    let wq = gen_points(5000, 2); let kq = gen_points(2000, 3);
    let t0 = Instant::now();
    let t = rtree_build(&boxes, 16);
    let t1 = Instant::now();
    let (mut out, mut stack) = (Vec::new(), Vec::new());
    let (mut hits, mut sum) = (0i64, 0i64);
    for q in 0..5000 {
        let (x, y) = (wq[2 * q], wq[2 * q + 1]);
        rtree_query_bbox(&t, x, y, x + 10.0, y + 10.0, &mut out, &mut stack);
        hits += out.len() as i64; for &id in out.iter() { sum += id as i64; }
    }
    let t2 = Instant::now();
    let mut kn = 0i64;
    for q in 0..2000 {
        rtree_knn(&t, kq[2 * q], kq[2 * q + 1], 10, &mut out);
        for (i, &id) in out.iter().enumerate() { kn += (i as i64 + 1) * id as i64; }
    }
    let t3 = Instant::now();
    let ms = |a: Instant, b: Instant| (b - a).as_secs_f64() * 1e3;
    let _ = t.height;
    println!("RESULT name=rtree checksum={}:{}:{} ms={:.3} build_ms={:.3} bbox_ms={:.3} knn_ms={:.3}", hits, sum, kn, ms(t0, t3), ms(t0, t1), ms(t1, t2), ms(t2, t3));
}

// ------------------------------------------------------------------ Delaunator sweep
struct DT<'a> { c: &'a [f64], hs: usize, tl: usize, hstart: usize, tri: Vec<i32>, half: Vec<i32>, hprev: Vec<usize>, hnext: Vec<usize>, htri: Vec<i32>, hash: Vec<i64>, cx: f64, cy: f64, stack: Vec<usize> }
fn orient_fast_abs(ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> i32 {
    let l = (ax - cx) * (by - cy); let r = (ay - cy) * (bx - cx); let det = l - r;
    let b = 3.3306690738754716e-16 * (l.abs() + r.abs());
    if det > b { 1 } else if det < -b { -1 } else { 2 }
}
fn dt_orient(c: &[f64], a: usize, b: usize, d: usize) -> i32 {
    let s = orient_fast_abs(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * d], c[2 * d + 1]);
    if s == 2 { orient_exact(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * d], c[2 * d + 1]) } else { s }
}
fn dt_incircle(c: &[f64], a: usize, b: usize, cc: usize, d: usize) -> i32 {
    let (dx, dy) = (c[2 * d], c[2 * d + 1]);
    let (adx, ady, bdx, bdy, cdx, cdy) = (c[2 * a] - dx, c[2 * a + 1] - dy, c[2 * b] - dx, c[2 * b + 1] - dy, c[2 * cc] - dx, c[2 * cc + 1] - dy);
    let (bc1, bc2, al) = (bdx * cdy, cdx * bdy, adx * adx + ady * ady);
    let (ca1, ca2, bl) = (cdx * ady, adx * cdy, bdx * bdx + bdy * bdy);
    let (ab1, ab2, cl) = (adx * bdy, bdx * ady, cdx * cdx + cdy * cdy);
    let det = al * (bc1 - bc2) + bl * (ca1 - ca2) + cl * (ab1 - ab2);
    let perm = (bc1.abs() + bc2.abs()) * al + (ca1.abs() + ca2.abs()) * bl + (ab1.abs() + ab2.abs()) * cl;
    let bound = 1.1102230246251577e-15 * perm;
    if det > bound { 1 } else if det < -bound { -1 } else { incircle_exact(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * cc], c[2 * cc + 1], dx, dy) }
}
impl<'a> DT<'a> {
    fn link(&mut self, a: usize, b: i32) { self.half[a] = b; if b >= 0 { self.half[b as usize] = a as i32; } }
    fn add(&mut self, i0: usize, i1: usize, i2: usize, a: i32, b: i32, c: i32) -> usize {
        let e = self.tl; self.tri[e] = i0 as i32; self.tri[e + 1] = i1 as i32; self.tri[e + 2] = i2 as i32;
        self.link(e, a); self.link(e + 1, b); self.link(e + 2, c); self.tl += 3; e
    }
    fn hash_key(&self, i: usize) -> usize {
        let dx = self.c[2 * i] - self.cx; let dy = self.c[2 * i + 1] - self.cy;
        let p = dx / (dx.abs() + dy.abs());
        let v = if dy > 0.0 { 3.0 - p } else { 1.0 + p };
        let k = v / 4.0 * self.hs as f64;
        if k > 0.0 && k < 1e15 { (k as i64 % self.hs as i64) as usize } else { 0 }
    }
    fn legalize(&mut self, mut a: usize) -> usize {
        let mut sp = 0; let mut ar;
        loop {
            let b = self.half[a]; let a0 = a - a % 3; ar = a0 + (a + 2) % 3;
            if b < 0 { if sp == 0 { break; } sp -= 1; a = self.stack[sp]; continue; }
            let b = b as usize; let b0 = b - b % 3; let al = a0 + (a + 1) % 3; let bl = b0 + (b + 2) % 3;
            let (p0, pr, pl, p1) = (self.tri[ar] as usize, self.tri[a] as usize, self.tri[al] as usize, self.tri[bl] as usize);
            if dt_incircle(self.c, p0, pr, pl, p1) > 0 {
                self.tri[a] = p1 as i32; self.tri[b] = p0 as i32;
                let hbl = self.half[bl];
                if hbl < 0 {
                    let mut e = self.hstart;
                    loop { if self.htri[e] == bl as i32 { self.htri[e] = a as i32; break; } e = self.hprev[e]; if e == self.hstart { break; } }
                }
                self.link(a, hbl); let har = self.half[ar]; self.link(b, har); self.link(ar, bl as i32);
                if sp >= self.stack.len() { self.stack.push(0); }
                self.stack[sp] = b0 + (b + 1) % 3; sp += 1;
            } else { if sp == 0 { break; } sp -= 1; a = self.stack[sp]; }
        }
        ar
    }
}
fn dist2(c: &[f64], i: usize, x: f64, y: f64) -> f64 { let dx = c[2 * i] - x; let dy = c[2 * i + 1] - y; dx * dx + dy * dy }
fn circumradius(c: &[f64], a: usize, b: usize, d: usize) -> f64 {
    let (ax, ay) = (c[2 * a], c[2 * a + 1]);
    let (dx, dy, ex, ey) = (c[2 * b] - ax, c[2 * b + 1] - ay, c[2 * d] - ax, c[2 * d + 1] - ay);
    let (bl, cl) = (dx * dx + dy * dy, ex * ex + ey * ey); let den = 0.5 / (dx * ey - dy * ex);
    let x = (ey * bl - dy * cl) * den; let y = (dx * cl - ex * bl) * den;
    x * x + y * y
}
fn delaunay_mesh(c: &[f64]) -> (Vec<i32>, Vec<i32>) {
    let n = c.len() / 2;
    let (mut minx, mut miny, mut maxx, mut maxy) = (c[0], c[1], c[0], c[1]);
    for i in 1..n { let (x, y) = (c[2 * i], c[2 * i + 1]); if x < minx { minx = x; } else if x > maxx { maxx = x; } if y < miny { miny = y; } else if y > maxy { maxy = y; } }
    let (cx, cy) = (0.5 * (minx + maxx), 0.5 * (miny + maxy));
    let mut i0 = 0; for i in 1..n { if dist2(c, i, cx, cy) < dist2(c, i0, cx, cy) { i0 = i; } }
    let mut i1: i64 = -1;
    for i in 0..n { let d = dist2(c, i, c[2 * i0], c[2 * i0 + 1]); if d > 0.0 && (i1 < 0 || d < dist2(c, i1 as usize, c[2 * i0], c[2 * i0 + 1])) { i1 = i as i64; } }
    let i1u = i1 as usize; let mut i2: i64 = -1;
    for i in 0..n {
        if i == i0 || i == i1u { continue; }
        let r = circumradius(c, i0, i1u, i);
        if r < f64::INFINITY && (i2 < 0 || r < circumradius(c, i0, i1u, i2 as usize)) && dt_orient(c, i0, i1u, i) != 0 { i2 = i as i64; }
    }
    if i2 < 0 { return (Vec::new(), Vec::new()); }
    let (mut i1, mut i2) = (i1u, i2 as usize);
    if dt_orient(c, i0, i1, i2) < 0 { std::mem::swap(&mut i1, &mut i2); }
    let (ax, ay) = (c[2 * i0], c[2 * i0 + 1]);
    let (dx, dy, ex, ey) = (c[2 * i1] - ax, c[2 * i1 + 1] - ay, c[2 * i2] - ax, c[2 * i2 + 1] - ay);
    let (bl, cl) = (dx * dx + dy * dy, ex * ex + ey * ey); let den = 0.5 / (dx * ey - dy * ex);
    let (ccx, ccy) = (ax + (ey * bl - dy * cl) * den, ay + (dx * cl - ex * bl) * den);
    let mut tr: Vec<Trip> = (0..n).map(|i| Trip { k1: dist2(c, i, ccx, ccy), k2: 0.0, id: i as i32 }).collect();
    sort_trips(&mut tr);
    let t3 = 3 * if 2 * n > 6 { 2 * n - 5 } else { 1 };
    let hs = isqrt_ceil(n);
    let mut t = DT { c, hs, tl: 0, hstart: i0, tri: vec![0; t3], half: vec![0; t3], hprev: vec![0; n], hnext: vec![0; n], htri: vec![0; n], hash: vec![-1; hs], cx: ccx, cy: ccy, stack: vec![0; 512] };
    t.hnext[i0] = i1; t.hprev[i2] = i1; t.hnext[i1] = i2; t.hprev[i0] = i2; t.hnext[i2] = i0; t.hprev[i1] = i0;
    t.htri[i0] = 0; t.htri[i1] = 1; t.htri[i2] = 2;
    let k0 = t.hash_key(i0); t.hash[k0] = i0 as i64; let k1 = t.hash_key(i1); t.hash[k1] = i1 as i64; let k2 = t.hash_key(i2); t.hash[k2] = i2 as i64;
    t.add(i0, i1, i2, -1, -1, -1);
    let mut kp: i64 = -1;
    for k in 0..n {
        let i = tr[k].id as usize;
        if kp >= 0 { let kq = kp as usize; if (c[2 * i] - c[2 * kq]).abs() <= 2.220446049250313e-16 && (c[2 * i + 1] - c[2 * kq + 1]).abs() <= 2.220446049250313e-16 { continue; } }
        kp = i as i64;
        if i == i0 || i == i1 || i == i2 { continue; }
        let key = t.hash_key(i); let mut start: i64 = -1;
        for j in 0..hs { start = t.hash[(key + j) % hs]; if start >= 0 && start as usize != t.hnext[start as usize] { break; } }
        let start = t.hprev[if start < 0 { t.hstart } else { start as usize }];
        let mut e = start; let mut found = true;
        loop { let q = t.hnext[e]; if dt_orient(c, i, e, q) < 0 { break; } e = q; if e == start { found = false; break; } }
        if !found { continue; }
        let he = t.htri[e]; let ne = t.hnext[e];
        let mut tt = t.add(e, i, ne, -1, -1, he);
        let ar = t.legalize(tt + 2); t.htri[i] = ar as i32; t.htri[e] = tt as i32;
        let mut nn = t.hnext[e];
        loop {
            let q = t.hnext[nn];
            if !(dt_orient(c, i, nn, q) < 0) { break; }
            let (hi_, hn) = (t.htri[i], t.htri[nn]);
            tt = t.add(nn, i, q, hi_, -1, hn);
            let ar = t.legalize(tt + 2); t.htri[i] = ar as i32; t.hnext[nn] = nn; nn = q;
        }
        if e == start {
            loop {
                let q = t.hprev[e];
                if !(dt_orient(c, i, q, e) < 0) { break; }
                let (he, hq) = (t.htri[e], t.htri[q]);
                tt = t.add(q, i, e, -1, he, hq);
                t.legalize(tt + 2); t.htri[q] = tt as i32; t.hnext[e] = e; e = q;
            }
        }
        t.hstart = e; t.hprev[i] = e; t.hnext[e] = i; t.hprev[nn] = i; t.hnext[i] = nn;
        let ki = t.hash_key(i); t.hash[ki] = i as i64; let ke = t.hash_key(e); t.hash[ke] = e as i64;
    }
    t.tri.truncate(t.tl);
    t.half.truncate(t.tl);
    (t.tri, t.half)
}
fn delaunay(c: &[f64]) -> Vec<i32> { delaunay_mesh(c).0 }
fn bench_delaunay() {
    let pts = gen_points(50000, 4);
    let t0 = Instant::now(); let tri = delaunay(&pts); let t1 = Instant::now();
    let mut h: u32 = 0;
    for k in 0..tri.len() / 3 {
        let (x, y, z) = (tri[3 * k] as u64, tri[3 * k + 1] as u64, tri[3 * k + 2] as u64);
        let a = x.min(y).min(z); let c = x.max(y).max(z); let b = x + y + z - a - c;
        h = h.wrapping_add((a.wrapping_mul(2654435761).wrapping_add(b.wrapping_mul(2246822519)).wrapping_add(c.wrapping_mul(3266489917))) as u32);
    }
    println!("RESULT name=delaunay checksum={}:{} ms={:.3}", tri.len() / 3, h, (t1 - t0).as_secs_f64() * 1e3);
}

// ------------------------------------------------------------------ hull, pip
fn bench_hull() {
    let n = 200000; let c = gen_points(n, 5);
    let t0 = Instant::now();
    let mut tr: Vec<Trip> = (0..n).map(|i| Trip { k1: c[2 * i], k2: c[2 * i + 1], id: i as i32 }).collect();
    sort_trips(&mut tr);
    let mut h: Vec<usize> = Vec::with_capacity(2 * n + 2);
    let turn = |h: &Vec<usize>, p: usize| { let (a, b) = (h[h.len() - 2], h[h.len() - 1]); orient(c[2 * a], c[2 * a + 1], c[2 * b], c[2 * b + 1], c[2 * p], c[2 * p + 1]) };
    for i in 0..n { let p = tr[i].id as usize; while h.len() >= 2 && turn(&h, p) <= 0 { h.pop(); } h.push(p); }
    let lim = h.len();
    for i in (0..n - 1).rev() { let p = tr[i].id as usize; while h.len() > lim && turn(&h, p) <= 0 { h.pop(); } h.push(p); }
    let cnt = h.len() - 1;
    let t1 = Instant::now();
    let s: i64 = (0..cnt).map(|i| (i as i64 + 1) * h[i] as i64).sum();
    println!("RESULT name=hull checksum={}:{} ms={:.3}", cnt, s, (t1 - t0).as_secs_f64() * 1e3);
}
#[inline] fn is_finite(x: f64) -> bool { x == x && x < f64::INFINITY && x > f64::NEG_INFINITY }
#[inline] fn between(a: f64, b: f64, p: f64) -> bool { (!(p < a) && !(p > b)) || (!(p < b) && !(p > a)) }
fn pip_ring(r: &[f64], px: f64, py: f64) -> i32 {
    let n = r.len() / 2; let mut cnt = 0;
    for i in 0..n {
        let j = if i + 1 == n { 0 } else { i + 1 };
        let (ay, by) = (r[2 * i + 1], r[2 * j + 1]);
        let up;
        if ay > py { if by > py { continue; } up = false; }
        else if by > py { up = true; }
        else if ay != py { continue; }
        else {
            let (ax, bx) = (r[2 * i], r[2 * j]);
            if ax == px { return -1; }
            if by == py && is_finite(ax) && is_finite(bx) && between(ax, bx, px) { return -1; }
            continue;
        }
        let (ax, bx) = (r[2 * i], r[2 * j]);
        if !(is_finite(ax) && is_finite(ay) && is_finite(bx) && is_finite(by)) { continue; }
        let o = orient(ax, ay, bx, by, px, py);
        if o == 0 { if between(ax, bx, px) && between(ay, by, py) { return -1; } continue; }
        if if up { o > 0 } else { o < 0 } { cnt += 1; }
    }
    cnt & 1
}
fn bench_pip() {
    let mut ring = vec![0.0; 2000]; let mut s = 6u64;
    for i in 0..1000 {
        s = lcg(s);
        ring[2 * i] = if i < 500 { (2 * i) as f64 } else { (999 - 2 * (i - 500)) as f64 };
        ring[2 * i + 1] = if i < 500 { 300.0 + 100.0 * u01(s) } else { 600.0 + 100.0 * u01(s) };
    }
    let q = gen_points(100000, 7);
    let t0 = Instant::now();
    let (mut ins, mut bnd, mut sum) = (0i64, 0i64, 0i64);
    for i in 0..100000 { let c = pip_ring(&ring, q[2 * i], q[2 * i + 1]); if c < 0 { bnd += 1; } else if c == 1 { ins += 1; sum += i as i64; } }
    let t1 = Instant::now();
    println!("RESULT name=pip checksum={}:{}:{} ms={:.3}", ins, bnd, sum, (t1 - t0).as_secs_f64() * 1e3);
}

// ------------------------------------------------------------------ WKB polygons
struct Poly { layout: u32, rings: Vec<Vec<f64>> }
fn rd32(s: &[u8], p: usize, be: bool) -> u32 { let b = [s[p], s[p + 1], s[p + 2], s[p + 3]]; if be { u32::from_be_bytes(b) } else { u32::from_le_bytes(b) } }
fn wkb_decode_polygon(s: &[u8]) -> Option<Poly> {
    let len = s.len();
    if len < 5 || s[0] > 1 { return None; }
    let be = s[0] == 0; let ty = rd32(s, 1, be);
    let srid = ty & 0x2000_0000 != 0; let ez = ty & 0x8000_0000 != 0; let em = ty & 0x4000_0000 != 0;
    let base = ty & 0x1FFF_FFFF; let iso = base % 1000; let dim = base / 1000;
    let layout: i64 = if ez || em { if dim > 0 { -1 } else { (if ez { 1 } else { 0 }) + (if em { 2 } else { 0 }) } } else if dim <= 3 { dim as i64 } else { -1 };
    if iso != 3 || layout < 0 { return None; }
    let mut pos = 5 + if srid { 4 } else { 0 };
    let stride = match layout { 0 => 2, 3 => 4, _ => 3 };
    if pos + 4 > len { return None; }
    let nr = rd32(s, pos, be) as usize; pos += 4;
    if nr > (len - pos) / 4 || nr > 1048576 { return None; }
    let mut rings = Vec::with_capacity(nr); let mut coords = 0usize;
    for _ in 0..nr {
        if pos + 4 > len { return None; }
        let np = rd32(s, pos, be) as usize; pos += 4;
        if np > (len - pos) / (8 * stride) || coords + np > 16777216 { return None; }
        let lanes = np * stride; let mut v = Vec::with_capacity(lanes);
        for k in 0..lanes {
            let o = pos + 8 * k; let mut b = [0u8; 8]; b.copy_from_slice(&s[o..o + 8]);
            let x = if be { f64::from_be_bytes(b) } else { f64::from_le_bytes(b) };
            if !is_finite(x) { return None; }
            v.push(x);
        }
        rings.push(v); pos += 8 * lanes; coords += np;
    }
    if pos != len { return None; }
    Some(Poly { layout: layout as u32, rings })
}
fn wkb_encode_polygon(p: &Poly) -> Vec<u8> {
    let mut n = 9; for r in &p.rings { n += 4 + 8 * r.len(); }
    let mut o = Vec::with_capacity(n);
    o.push(1u8); o.extend_from_slice(&(3 + 1000 * p.layout).to_le_bytes()); o.extend_from_slice(&(p.rings.len() as u32).to_le_bytes());
    let stride = match p.layout { 0 => 2, 3 => 4, _ => 3 };
    for r in &p.rings { o.extend_from_slice(&((r.len() / stride) as u32).to_le_bytes()); for x in r { o.extend_from_slice(&x.to_le_bytes()); } }
    o
}
fn bench_wkb() {
    let n = 50000; let mut ws: Vec<Vec<u8>> = Vec::with_capacity(n); let mut s = 8u64;
    for j in 0..n {
        let m = 8 + j % 9; let hole = j % 5 == 0;
        let mut rings = Vec::new();
        for r in 0..(if hole { 2 } else { 1 }) {
            let mm = if r == 0 { m } else { 5 }; let mut v = vec![0.0; 2 * (mm + 1)];
            for i in 0..mm { s = lcg(s); v[2 * i] = 1000.0 * u01(s); s = lcg(s); v[2 * i + 1] = 1000.0 * u01(s); }
            v[2 * mm] = v[0]; v[2 * mm + 1] = v[1]; rings.push(v);
        }
        ws.push(wkb_encode_polygon(&Poly { layout: 0, rings }));
    }
    let t0 = Instant::now();
    let mut os: Vec<Vec<u8>> = Vec::with_capacity(n);
    for w in &ws { let p = wkb_decode_polygon(w).expect("decode failed"); os.push(wkb_encode_polygon(&p)); }
    let t1 = Instant::now();
    let (mut eq, mut bytes) = (0i64, 0i64);
    for j in 0..n { if os[j] == ws[j] { eq += 1; } bytes += os[j].len() as i64; }
    println!("RESULT name=wkb checksum={}:{} ms={:.3}", eq, bytes, (t1 - t0).as_secs_f64() * 1e3);
}

fn main() {
    let w = std::env::args().nth(1).unwrap_or_default();
    match w.as_str() {
        "rtree" => bench_rtree(), "delaunay" => bench_delaunay(), "hull" => bench_hull(), "pip" => bench_pip(), "wkb" => bench_wkb(),
        _ => { eprintln!("usage: geo_bench <rtree|delaunay|hull|pip|wkb>"); std::process::exit(2); }
    }
}
