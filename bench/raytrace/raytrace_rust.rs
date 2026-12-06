// bench/raytrace/raytrace_rust.rs -- Rust baseline for bench/raytrace (exp.mesh + exp.bvh + exp.raytrace).
//
// Same algorithms (stackless skip-link traversal included) and floating-point evaluation order as raytrace_c.c and lib/exp/{bvh_build,bvh,raytrace}.aln
// (rustc never contracts a*b+c into a fused multiply-add), so the RGBA output is bit-identical. Multi-core
// rendering uses std::thread::scope workers that claim rows from an AtomicUsize.
//
// Build: rustc -C opt-level=3 -C target-cpu=native raytrace_rust.rs -o raytrace_rust
// Usage: raytrace_rust build <mesh.stl> <rounds>
//        raytrace_rust render <scene.stl> <out.rgba> <width> <height> <spp> <depth> <threads>
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

struct Mesh {
    nt: usize,
    pos: Vec<f64>,
    mat: Vec<usize>,
}

struct Bvh {
    nb: Vec<f64>,
    nm: Vec<i32>,
    tv: Vec<f64>,
    tb: Vec<f64>,
    ids: Vec<i32>,
    sk: Vec<i32>,
    nodes: usize,
    nt: usize,
    depth: usize,
    leaves: usize,
    sah: f64,
}

fn load_stl(path: &str) -> Option<Mesh> {
    let buf = std::fs::read(path).ok()?;
    if buf.len() < 84 {
        return None;
    }
    let nt = u32::from_le_bytes([buf[80], buf[81], buf[82], buf[83]]) as usize;
    if 84 + 50 * nt != buf.len() {
        return None;
    }
    let mut pos = vec![0.0f64; 9 * nt];
    let mut mat = vec![0usize; nt];
    for k in 0..nt {
        let r = &buf[84 + 50 * k..];
        for j in 0..9 {
            let o = 12 + 4 * j;
            pos[9 * k + j] = f32::from_le_bytes([r[o], r[o + 1], r[o + 2], r[o + 3]]) as f64;
        }
        mat[k] = u16::from_le_bytes([r[48], r[49]]) as usize;
    }
    Some(Mesh { nt, pos, mat })
}

// ---------------------------------------------------------------------------------------------------------------
// BVH build
// ---------------------------------------------------------------------------------------------------------------

const BINS: usize = 16;
const MAX_LEAF: usize = 4;
const MAX_DEPTH: usize = 64;
const CT: f64 = 1.0;
const CI: f64 = 1.0;
const RESET: [f64; 6] = [f64::INFINITY, f64::INFINITY, f64::INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY];

fn box_area(b: &[f64]) -> f64 {
    let (dx, dy, dz) = (b[3] - b[0], b[4] - b[1], b[5] - b[2]);
    if dx < 0.0 || dy < 0.0 || dz < 0.0 {
        return 0.0;
    }
    2.0 * ((dx * dy + dy * dz) + dz * dx)
}

fn grow(b: &mut [f64], x0: f64, y0: f64, z0: f64, x1: f64, y1: f64, z1: f64) {
    if x0 < b[0] {
        b[0] = x0;
    }
    if y0 < b[1] {
        b[1] = y0;
    }
    if z0 < b[2] {
        b[2] = z0;
    }
    if x1 > b[3] {
        b[3] = x1;
    }
    if y1 > b[4] {
        b[4] = y1;
    }
    if z1 > b[5] {
        b[5] = z1;
    }
}

fn bin_of(c: f64, lo: f64, k: f64, nb: usize) -> usize {
    let x = (c - lo) * k;
    if x < 0.0 {
        return 0;
    }
    let b = if !(x < 32.0) { 31 } else { x as usize };
    if b >= nb {
        nb - 1
    } else {
        b
    }
}

fn min3(a: f64, b: f64, c: f64) -> f64 {
    if a < b {
        if a < c {
            a
        } else {
            c
        }
    } else if b < c {
        b
    } else {
        c
    }
}

fn max3(a: f64, b: f64, c: f64) -> f64 {
    if a > b {
        if a > c {
            a
        } else {
            c
        }
    } else if b > c {
        b
    } else {
        c
    }
}

struct Split {
    k: [f64; 3],
    lo: [f64; 3],
    bins: [[[f64; 7]; 32]; 3],
}

// Returns (mid, axis); mid == s means leaf.
fn choose_split(sp: &mut Split, r: &mut [f64], s: usize, e: usize, d: usize, node: &[f64; 6], cent: &[f64; 6]) -> (usize, i32) {
    let cnt = e - s;
    let nb = if cnt < BINS { if cnt < 2 { 2 } else { cnt } } else { BINS };
    let f = nb as f64 * 0.9999990463256836;
    for a in 0..3 {
        let ex = cent[3 + a] - cent[a];
        let q = f / ex;
        sp.k[a] = if ex > 0.0 && (q - q) == 0.0 { q } else { 0.0 };
        sp.lo[a] = cent[a];
    }
    let area = box_area(node);
    let inv_area = if area > 0.0 { 1.0 / area } else { 0.0 };
    let (ex, ey, ez) = (cent[3] - cent[0], cent[4] - cent[1], cent[5] - cent[2]);
    let wide = if !(ex < ey) && !(ex < ez) { 0 } else if !(ey < ez) { 1 } else { 2 };
    let median = (s + e) / 2;
    let small = cnt <= MAX_LEAF;
    if cnt <= 1 {
        return (s, -1);
    }
    if d >= MAX_DEPTH {
        return if small { (s, -1) } else { (median, wide) };
    }
    for a in 0..3 {
        for i in 0..nb {
            sp.bins[a][i][0] = 0.0;
            sp.bins[a][i][1..7].copy_from_slice(&RESET);
        }
    }
    for i in s..e {
        let o = &r[10 * i..10 * i + 10];
        for a in 0..3 {
            if !(sp.k[a] > 0.0) {
                continue;
            }
            let bn = &mut sp.bins[a][bin_of(o[a], sp.lo[a], sp.k[a], nb)];
            bn[0] = bn[0] + 1.0;
            grow(&mut bn[1..7], o[3], o[4], o[5], o[6], o[7], o[8]);
        }
    }
    let (mut best_axis, mut best_split, mut best_cost) = (-1i32, 0usize, 1e308f64);
    let mut parea = [0.0f64; 32];
    let mut pcnt = [0.0f64; 32];
    for a in 0..3 {
        if !(sp.k[a] > 0.0) {
            continue;
        }
        let mut lbox = RESET;
        let mut cl = 0.0;
        for i in 0..nb - 1 {
            let bn = &sp.bins[a][i];
            if bn[0] > 0.0 {
                cl = cl + bn[0];
                grow(&mut lbox, bn[1], bn[2], bn[3], bn[4], bn[5], bn[6]);
            }
            parea[i] = box_area(&lbox);
            pcnt[i] = cl;
        }
        let mut rbox = RESET;
        let mut c2 = 0.0;
        for i in (1..nb).rev() {
            let bn = &sp.bins[a][i];
            if bn[0] > 0.0 {
                c2 = c2 + bn[0];
                grow(&mut rbox, bn[1], bn[2], bn[3], bn[4], bn[5], bn[6]);
            }
            let lcnt = pcnt[i - 1];
            let cost = CT + (CI * inv_area) * (parea[i - 1] * lcnt + box_area(&rbox) * c2);
            if lcnt > 0.0 && c2 > 0.0 && cost < best_cost {
                best_axis = a as i32;
                best_split = i;
                best_cost = cost;
            }
        }
    }
    if best_axis < 0 {
        return if small { (s, -1) } else { (median, wide) };
    }
    if !(best_cost < CI * cnt as f64) && small {
        return (s, -1);
    }
    let a = best_axis as usize;
    let (mut i, mut j) = (s as isize, e as isize - 1);
    while i <= j {
        if bin_of(r[10 * i as usize + a], sp.lo[a], sp.k[a], nb) < best_split {
            i += 1;
        } else {
            for t in 0..10 {
                r.swap(10 * i as usize + t, 10 * j as usize + t);
            }
            j -= 1;
        }
    }
    let mid = i as usize;
    if mid <= s || mid >= e {
        return (median, best_axis);
    }
    (mid, best_axis)
}

fn bvh_build(m: &Mesh) -> Bvh {
    let nt = m.nt;
    let mut mx = 0.0f64;
    for &v in &m.pos {
        let a = if v < 0.0 { 0.0 - v } else { v };
        if a > mx {
            mx = a;
        }
    }
    let mut pad = mx * 4.656612873077393e-10;
    if !(pad > 9.332636185032189e-302) {
        pad = 9.332636185032189e-302;
    }
    let mut r = vec![0.0f64; 10 * nt];
    for k in 0..nt {
        let p = &m.pos[9 * k..9 * k + 9];
        let (x0, y0, z0) = (min3(p[0], p[3], p[6]) - pad, min3(p[1], p[4], p[7]) - pad, min3(p[2], p[5], p[8]) - pad);
        let (x1, y1, z1) = (max3(p[0], p[3], p[6]) + pad, max3(p[1], p[4], p[7]) + pad, max3(p[2], p[5], p[8]) + pad);
        let o = &mut r[10 * k..10 * k + 10];
        o.copy_from_slice(&[0.5 * x0 + 0.5 * x1, 0.5 * y0 + 0.5 * y1, 0.5 * z0 + 0.5 * z1, x0, y0, z0, x1, y1, z1, k as f64]);
    }
    let maxn = if nt < 1 { 1 } else { 2 * nt - 1 };
    let mut nb = vec![0.0f64; 6 * maxn];
    let mut nm = vec![0i32; 2 * maxn];
    let mut ws: Vec<[usize; 4]> = vec![[0, 0, nt, 0]];
    let (mut next, mut maxd) = (1usize, 0usize);
    let mut sp = Box::new(Split { k: [0.0; 3], lo: [0.0; 3], bins: [[[0.0; 7]; 32]; 3] });
    while let Some(&w) = ws.last() {
        let [node, s, e, d] = w;
        let mut nbox = RESET;
        let mut cbox = RESET;
        for i in s..e {
            let o = &r[10 * i..10 * i + 10];
            grow(&mut nbox, o[3], o[4], o[5], o[6], o[7], o[8]);
            grow(&mut cbox, o[0], o[1], o[2], o[0], o[1], o[2]);
        }
        nb[6 * node..6 * node + 6].copy_from_slice(&nbox);
        let (mid, axis) = choose_split(&mut sp, &mut r, s, e, d, &nbox, &cbox);
        if d > maxd {
            maxd = d;
        }
        if mid <= s {
            nm[2 * node] = s as i32;
            nm[2 * node + 1] = (e - s) as i32;
            ws.pop();
        } else {
            nm[2 * node] = next as i32;
            nm[2 * node + 1] = -1 - if axis < 0 { 0 } else { axis };
            let top = ws.len() - 1;
            ws[top] = [next + 1, mid, e, d + 1];
            ws.push([next, s, mid, d + 1]);
            next += 2;
        }
    }
    let mut tv = vec![0.0f64; 9 * nt];
    let mut tb = vec![0.0f64; 6 * nt];
    let mut ids = vec![0i32; nt];
    for k in 0..nt {
        let id = r[10 * k + 9] as usize;
        ids[k] = id as i32;
        tv[9 * k..9 * k + 9].copy_from_slice(&m.pos[9 * id..9 * id + 9]);
        tb[6 * k..6 * k + 6].copy_from_slice(&r[10 * k + 3..10 * k + 9]);
    }
    let (mut acc, mut leaves) = (0.0f64, 0usize);
    for i in 0..next {
        let a = box_area(&nb[6 * i..6 * i + 6]);
        let c = nm[2 * i + 1];
        if c >= 0 {
            acc = acc + a * (CI * c as f64);
            leaves += 1;
        } else {
            acc = acc + a * CT;
        }
    }
    let ra = box_area(&nb[0..6]);
    nb.truncate(6 * next);
    nm.truncate(2 * next);
    let mut sk = vec![-1i32; 8 * next];
    for o in 0..8usize {
        let base = o * next;
        for i in 0..next {
            let (a, c) = (nm[2 * i] as usize, nm[2 * i + 1]);
            if c >= 0 {
                continue;
            }
            let neg = (o >> ((-1 - c) as usize)) & 1 == 1;
            let (c1, c2) = if neg { (a + 1, a) } else { (a, a + 1) };
            sk[base + c1] = c2 as i32;
            sk[base + c2] = sk[base + i];
        }
    }
    Bvh { nb, nm, tv, tb, ids, sk, nodes: next, nt, depth: maxd, leaves, sah: if ra > 0.0 { acc / ra } else { 0.0 } }
}

// ---------------------------------------------------------------------------------------------------------------
// Traversal
// ---------------------------------------------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct Ray {
    o: [f64; 3],
    d: [f64; 3],
    tmin: f64,
    tmax: f64,
}

struct Aux {
    inv: [f64; 3],
    no: [usize; 3],
}

#[inline(always)]
fn mt_hit(tv: &[f64], k: usize, r: &Ray) -> Option<f64> {
    let p = &tv[9 * k..9 * k + 9];
    let (v0x, v0y, v0z) = (p[0], p[1], p[2]);
    let (e2x, e2y, e2z) = (p[6] - v0x, p[7] - v0y, p[8] - v0z);
    let (dx, dy, dz) = (r.d[0], r.d[1], r.d[2]);
    let (px, py, pz) = (dy * e2z - dz * e2y, dz * e2x - dx * e2z, dx * e2y - dy * e2x);
    let (e1x, e1y, e1z) = (p[3] - v0x, p[4] - v0y, p[5] - v0z);
    let det = (e1x * px + e1y * py) + e1z * pz;
    if det == 0.0 {
        return None;
    }
    let inv = 1.0 / det;
    let (sx, sy, sz) = (r.o[0] - v0x, r.o[1] - v0y, r.o[2] - v0z);
    let u = ((sx * px + sy * py) + sz * pz) * inv;
    if !(u >= 0.0 && u <= 1.0) {
        return None;
    }
    let (qx, qy, qz) = (sy * e1z - sz * e1y, sz * e1x - sx * e1z, sx * e1y - sy * e1x);
    let v = ((dx * qx + dy * qy) + dz * qz) * inv;
    let w = u + v;
    if !(v >= 0.0 && w <= 1.0) {
        return None;
    }
    Some(((e2x * qx + e2y * qy) + e2z * qz) * inv)
}

#[inline(always)]
fn slab(b: &[f64], r: &Ray, a: &Aux) -> [f64; 6] {
    [
        (b[a.no[0]] - r.o[0]) * a.inv[0],
        (b[3 - a.no[0]] - r.o[0]) * a.inv[0],
        (b[1 + a.no[1]] - r.o[1]) * a.inv[1],
        (b[4 - a.no[1]] - r.o[1]) * a.inv[1],
        (b[2 + a.no[2]] - r.o[2]) * a.inv[2],
        (b[5 - a.no[2]] - r.o[2]) * a.inv[2],
    ]
}

#[inline(always)]
fn overlaps(t: &[f64; 6], lo: f64, hi: f64) -> bool {
    let [tnx, tfx, tny, tfy, tnz, tfz] = *t;
    !(tnx > tfy || tnx > tfz || tny > tfx || tny > tfz || tnz > tfx || tnz > tfy || tnx > hi || tny > hi || tnz > hi
        || lo > tfx || lo > tfy || lo > tfz)
}

#[inline(always)]
fn contains(t: &[f64; 6], th: f64) -> bool {
    !(t[0] > th || t[2] > th || t[4] > th || th > t[1] || th > t[3] || th > t[5])
}

fn ray_setup(r: &Ray) -> Option<Aux> {
    for i in 0..3 {
        if !((r.o[i] - r.o[i]) == 0.0) || !((r.d[i] - r.d[i]) == 0.0) {
            return None;
        }
    }
    if r.d[0] == 0.0 && r.d[1] == 0.0 && r.d[2] == 0.0 {
        return None;
    }
    if !(r.tmin < r.tmax || r.tmin == r.tmax) {
        return None;
    }
    let inv = [1.0 / r.d[0], 1.0 / r.d[1], 1.0 / r.d[2]];
    let no = [if inv[0] < 0.0 { 3 } else { 0 }, if inv[1] < 0.0 { 3 } else { 0 }, if inv[2] < 0.0 { 3 } else { 0 }];
    Some(Aux { inv, no })
}

fn octant_base(b: &Bvh, a: &Aux) -> usize {
    ((a.no[0] == 3) as usize + 2 * (a.no[1] == 3) as usize + 4 * (a.no[2] == 3) as usize) * b.nodes
}

// Stackless near-first traversal over the octant's skip links.
fn trace_closest(b: &Bvh, r: &Ray) -> (i64, f64) {
    let a = match ray_setup(r) {
        Some(a) if b.nt > 0 => a,
        _ => return (-1, r.tmax),
    };
    let ob = octant_base(b, &a);
    let (mut node, mut bk, mut best) = (0i64, -1i64, r.tmax);
    while node >= 0 {
        let n = node as usize;
        let t = slab(&b.nb[6 * n..6 * n + 6], r, &a);
        if !overlaps(&t, r.tmin, best) {
            node = b.sk[ob + n] as i64;
            continue;
        }
        let (na, c) = (b.nm[2 * n] as usize, b.nm[2 * n + 1]);
        if c >= 0 {
            for ti in na..na + c as usize {
                let th = match mt_hit(&b.tv, ti, r) {
                    Some(th) => th,
                    None => continue,
                };
                if !(th >= r.tmin && th <= best) {
                    continue;
                }
                if !(th < best || bk < 0 || b.ids[ti] < b.ids[bk as usize]) {
                    continue;
                }
                if !contains(&slab(&b.tb[6 * ti..6 * ti + 6], r, &a), th) {
                    continue;
                }
                best = th;
                bk = ti as i64;
            }
            node = b.sk[ob + n] as i64;
        } else {
            let flip = a.no[(-1 - c) as usize] == 3;
            node = if flip { na as i64 + 1 } else { na as i64 };
        }
    }
    (bk, best)
}

fn trace_any(b: &Bvh, r: &Ray) -> bool {
    let a = match ray_setup(r) {
        Some(a) if b.nt > 0 => a,
        _ => return false,
    };
    let ob = octant_base(b, &a);
    let mut node = 0i64;
    while node >= 0 {
        let n = node as usize;
        let t = slab(&b.nb[6 * n..6 * n + 6], r, &a);
        if !overlaps(&t, r.tmin, r.tmax) {
            node = b.sk[ob + n] as i64;
            continue;
        }
        let (na, c) = (b.nm[2 * n] as usize, b.nm[2 * n + 1]);
        if c >= 0 {
            for ti in na..na + c as usize {
                let th = match mt_hit(&b.tv, ti, r) {
                    Some(th) => th,
                    None => continue,
                };
                if !(th >= r.tmin && th <= r.tmax) {
                    continue;
                }
                if contains(&slab(&b.tb[6 * ti..6 * ti + 6], r, &a), th) {
                    return true;
                }
            }
            node = b.sk[ob + n] as i64;
        } else {
            let flip = a.no[(-1 - c) as usize] == 3;
            node = if flip { na as i64 + 1 } else { na as i64 };
        }
    }
    false
}

// ---------------------------------------------------------------------------------------------------------------
// Path tracer
// ---------------------------------------------------------------------------------------------------------------

#[inline(always)]
fn hash32(x: u64) -> u32 {
    let a = x as u32;
    let b = (a ^ (a >> 16)).wrapping_mul(2146121005);
    let c = (b ^ (b >> 15)).wrapping_mul(2221713035);
    c ^ (c >> 16)
}

#[inline(always)]
fn rnd(ss: u32, d: usize) -> f64 {
    (hash32((ss as u64).wrapping_add((d as u64).wrapping_mul(1663821227))) >> 8) as f64 * 5.9604644775390625e-08
}

#[derive(Clone, Copy)]
struct Mat {
    kind: u8,
    c: [f64; 3],
    rough: f64,
    ior: f64,
    e: [f64; 3],
}

const MATS: [Mat; 7] = [
    Mat { kind: 0, c: [0.73, 0.73, 0.73], rough: 0.0, ior: 1.0, e: [0.0; 3] },
    Mat { kind: 0, c: [0.65, 0.05, 0.05], rough: 0.0, ior: 1.0, e: [0.0; 3] },
    Mat { kind: 0, c: [0.12, 0.45, 0.15], rough: 0.0, ior: 1.0, e: [0.0; 3] },
    Mat { kind: 3, c: [0.0; 3], rough: 0.0, ior: 1.0, e: [15.0, 15.0, 15.0] },
    Mat { kind: 1, c: [0.8, 0.85, 0.88], rough: 0.05, ior: 1.0, e: [0.0; 3] },
    Mat { kind: 2, c: [1.0, 1.0, 1.0], rough: 0.0, ior: 1.5, e: [0.0; 3] },
    Mat { kind: 0, c: [0.8, 0.55, 0.2], rough: 0.0, ior: 1.0, e: [0.0; 3] },
];

struct Scene {
    b: Bvh,
    tmat: Vec<usize>,
    lights: Vec<f64>,
    cdf: Vec<f64>,
    nl: usize,
    larea: f64,
    eps: f64,
    cam: [f64; 12],
    w: usize,
    h: usize,
    spp: usize,
    maxd: usize,
    seed: u32,
}

struct Path {
    ray: Ray,
    t: [f64; 3],
    l: [f64; 3],
    p: [f64; 3],
    n: [f64; 3],
    spec: bool,
    alive: bool,
    front: bool,
}

impl Path {
    fn add(&mut self, f: [f64; 3]) {
        for c in 0..3 {
            self.l[c] = self.l[c] + self.t[c] * f[c];
        }
    }
    fn set_ray(&mut self, o: [f64; 3], d: [f64; 3]) {
        self.ray = Ray { o, d, tmin: 0.0, tmax: f64::INFINITY };
    }
}

fn unit3(x: f64, y: f64, z: f64) -> [f64; 3] {
    let l = ((x * x + y * y) + z * z).sqrt();
    let inv = if l > 0.0 { 1.0 / l } else { 0.0 };
    [x * inv, y * inv, z * inv]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn camera(aspect: f64) -> [f64; 12] {
    let from = [0.0, 1.0, 3.9];
    let at = [0.0, 1.0, 0.0];
    let hh = 0.36;
    let hw = aspect * hh;
    let w = unit3(from[0] - at[0], from[1] - at[1], from[2] - at[2]);
    let cu = cross3([0.0, 1.0, 0.0], w);
    let u = unit3(cu[0], cu[1], cu[2]);
    let v = cross3(w, u);
    let h = [(2.0 * hw) * u[0], (2.0 * hw) * u[1], (2.0 * hw) * u[2]];
    let q = [(2.0 * hh) * v[0], (2.0 * hh) * v[1], (2.0 * hh) * v[2]];
    [
        from[0], from[1], from[2],
        (-0.5 * h[0] - 0.5 * q[0]) - w[0],
        (-0.5 * h[1] - 0.5 * q[1]) - w[1],
        (-0.5 * h[2] - 0.5 * q[2]) - w[2],
        h[0], h[1], h[2], q[0], q[1], q[2],
    ]
}

impl Scene {
    fn set_hit(&self, p: &mut Path, k: usize, t: f64) {
        let q = &self.b.tv[9 * k..9 * k + 9];
        let d = p.ray.d;
        p.p = [p.ray.o[0] + t * d[0], p.ray.o[1] + t * d[1], p.ray.o[2] + t * d[2]];
        let (e1x, e1y, e1z) = (q[3] - q[0], q[4] - q[1], q[5] - q[2]);
        let (e2x, e2y, e2z) = (q[6] - q[0], q[7] - q[1], q[8] - q[2]);
        let (nx, ny, nz) = (e1y * e2z - e1z * e2y, e1z * e2x - e1x * e2z, e1x * e2y - e1y * e2x);
        let inv = 1.0 / ((nx * nx + ny * ny) + nz * nz).sqrt();
        let (ux, uy, uz) = (nx * inv, ny * inv, nz * inv);
        let front = ((d[0] * ux + d[1] * uy) + d[2] * uz) < 0.0;
        let s = if front { 1.0 } else { -1.0 };
        p.n = [ux * s, uy * s, uz * s];
        p.front = front;
    }

    fn direct_light(&self, p: &mut Path, ss: u32, base: usize, mi: usize) {
        let target = rnd(ss, base + 2) * self.larea;
        let (mut lo, mut hi) = (0usize, self.nl);
        while lo + 1 < hi {
            let mid = (lo + hi) / 2;
            if self.cdf[mid - 1] > target {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        let su = rnd(ss, base + 3).sqrt();
        let u2 = rnd(ss, base + 4);
        let (ba, bb) = (su * (1.0 - u2), su * u2);
        let l = &self.lights[14 * lo..14 * lo + 14];
        let q = [(l[0] + ba * l[3]) + bb * l[6], (l[1] + ba * l[4]) + bb * l[7], (l[2] + ba * l[5]) + bb * l[8]];
        let (wx, wy, wz) = (q[0] - p.p[0], q[1] - p.p[1], q[2] - p.p[2]);
        let d2 = (wx * wx + wy * wy) + wz * wz;
        let dist = d2.sqrt();
        let inv = 1.0 / dist;
        let (ux, uy, uz) = (wx * inv, wy * inv, wz * inv);
        let [nx, ny, nz] = p.n;
        let cs = (nx * ux + ny * uy) + nz * uz;
        let cl = 0.0 - ((l[9] * ux + l[10] * uy) + l[11] * uz);
        let eps = self.eps;
        if !(cs > 0.0 && cl > 0.0 && dist > 4.0 * eps) {
            return;
        }
        let sh = Ray { o: [p.p[0] + nx * eps, p.p[1] + ny * eps, p.p[2] + nz * eps], d: [ux, uy, uz], tmin: 0.0, tmax: dist - 2.0 * eps };
        if trace_any(&self.b, &sh) {
            return;
        }
        let g = (((cs * cl) / d2) * self.larea) * 0.3183098861837907;
        let (am, lm) = (&MATS[mi], &MATS[l[13] as usize]);
        p.add([(am.c[0] * lm.e[0]) * g, (am.c[1] * lm.e[1]) * g, (am.c[2] * lm.e[2]) * g]);
    }

    fn lambert(&self, p: &mut Path, ss: u32, base: usize, mi: usize) {
        if self.nl > 0 {
            self.direct_light(p, ss, base, mi);
        }
        let mut k: i64 = -1;
        for i in 0..16usize {
            let x = 2.0 * rnd(ss, base + 5 + 2 * i) - 1.0;
            let y = 2.0 * rnd(ss, base + 5 + 2 * i + 1) - 1.0;
            if x * x + y * y < 1.0 {
                k = i as i64;
                break;
            }
        }
        let (x, y) = if k < 0 {
            (0.0, 0.0)
        } else {
            let k = k as usize;
            (2.0 * rnd(ss, (base + 5) + 2 * k) - 1.0, 2.0 * rnd(ss, (base + 5) + (2 * k + 1)) - 1.0)
        };
        let zz = (1.0 - x * x) - y * y;
        let z = (if zz > 0.0 { zz } else { 0.0 }).sqrt();
        let [nx, ny, nz] = p.n;
        let sg = if nz < 0.0 { -1.0 } else { 1.0 };
        let a = -1.0 / (sg + nz);
        let bq = (nx * ny) * a;
        let (t1x, t1y, t1z) = (1.0 + ((sg * nx) * nx) * a, sg * bq, (0.0 - sg) * nx);
        let (t2x, t2y, t2z) = (bq, sg + (ny * ny) * a, 0.0 - ny);
        let eps = self.eps;
        let m = &MATS[mi];
        let o = [p.p[0] + nx * eps, p.p[1] + ny * eps, p.p[2] + nz * eps];
        p.set_ray(o, [(x * t1x + y * t2x) + z * nx, (x * t1y + y * t2y) + z * ny, (x * t1z + y * t2z) + z * nz]);
        p.t = [p.t[0] * m.c[0], p.t[1] * m.c[1], p.t[2] * m.c[2]];
        p.spec = false;
    }

    fn metal(&self, p: &mut Path, ss: u32, base: usize, mi: usize) {
        let d = p.ray.d;
        let [nx, ny, nz] = p.n;
        let dn = 2.0 * ((d[0] * nx + d[1] * ny) + d[2] * nz);
        let m = &MATS[mi];
        let rough = m.rough;
        let mut k: i64 = -1;
        for i in 0..16usize {
            let x = 2.0 * rnd(ss, base + 5 + 3 * i) - 1.0;
            let y = 2.0 * rnd(ss, base + 5 + 3 * i + 1) - 1.0;
            let z = 2.0 * rnd(ss, base + 5 + 3 * i + 2) - 1.0;
            if (x * x + y * y) + z * z < 1.0 {
                k = i as i64;
                break;
            }
        }
        let q = if k < 0 {
            [0.0; 3]
        } else {
            let k = k as usize;
            [
                2.0 * rnd(ss, (base + 5) + 3 * k) - 1.0,
                2.0 * rnd(ss, (base + 5) + (3 * k + 1)) - 1.0,
                2.0 * rnd(ss, (base + 5) + (3 * k + 2)) - 1.0,
            ]
        };
        let (rx, ry, rz) = ((d[0] - dn * nx) + rough * q[0], (d[1] - dn * ny) + rough * q[1], (d[2] - dn * nz) + rough * q[2]);
        let l = ((rx * rx + ry * ry) + rz * rz).sqrt();
        let inv = if l > 0.0 { 1.0 / l } else { 0.0 };
        let (ux, uy, uz) = (rx * inv, ry * inv, rz * inv);
        if !(((ux * nx + uy * ny) + uz * nz) > 0.0) {
            p.alive = false;
            return;
        }
        let eps = self.eps;
        let o = [p.p[0] + nx * eps, p.p[1] + ny * eps, p.p[2] + nz * eps];
        p.set_ray(o, [ux, uy, uz]);
        p.t = [p.t[0] * m.c[0], p.t[1] * m.c[1], p.t[2] * m.c[2]];
    }

    fn dielectric(&self, p: &mut Path, ss: u32, base: usize, mi: usize) {
        let d = p.ray.d;
        let [nx, ny, nz] = p.n;
        let m = &MATS[mi];
        let ior = m.ior;
        let eta = if p.front { 1.0 / ior } else { ior };
        let c0 = 0.0 - ((d[0] * nx + d[1] * ny) + d[2] * nz);
        let c = if c0 > 1.0 { 1.0 } else { c0 };
        let sin2 = 1.0 - c * c;
        let r0a = (1.0 - ior) / (1.0 + ior);
        let r0 = r0a * r0a;
        let mm = 1.0 - c;
        let m5 = (((mm * mm) * mm) * mm) * mm;
        let schlick = r0 + (1.0 - r0) * m5;
        let reflect = (eta * eta) * sin2 > 1.0 || rnd(ss, base + 2) < schlick;
        let eps = self.eps;
        let sgn = if reflect { eps } else { 0.0 - eps };
        let o = [p.p[0] + nx * sgn, p.p[1] + ny * sgn, p.p[2] + nz * sgn];
        let t = [p.t[0] * m.c[0], p.t[1] * m.c[1], p.t[2] * m.c[2]];
        if reflect {
            let d2 = 2.0 * (0.0 - c);
            p.set_ray(o, [d[0] - d2 * nx, d[1] - d2 * ny, d[2] - d2 * nz]);
        } else {
            let (px, py, pz) = (eta * (d[0] + c * nx), eta * (d[1] + c * ny), eta * (d[2] + c * nz));
            let k0 = 1.0 - ((px * px + py * py) + pz * pz);
            let k = 0.0 - (if k0 < 0.0 { 0.0 - k0 } else { k0 }).sqrt();
            p.set_ray(o, [px + k * nx, py + k * ny, pz + k * nz]);
        }
        p.t = t;
    }

    fn path_trace(&self, p: &mut Path, ss: u32) {
        for depth in 0..self.maxd {
            let (k, t) = trace_closest(&self.b, &p.ray);
            if k < 0 {
                return;
            }
            let k = k as usize;
            self.set_hit(p, k, t);
            let mi = self.tmat[k];
            let m = &MATS[mi];
            let base = depth * 64;
            if m.kind == 3 {
                if p.spec && p.front {
                    p.add(m.e);
                }
                return;
            }
            match m.kind {
                0 => self.lambert(p, ss, base, mi),
                1 => self.metal(p, ss, base, mi),
                _ => self.dielectric(p, ss, base, mi),
            }
            if p.alive && depth >= 3 {
                let [tr, tg, tb] = p.t;
                let m1 = if tr > tg { tr } else { tg };
                let mx = if m1 > tb { m1 } else { tb };
                let pr = if mx > 0.95 { 0.95 } else if mx < 0.05 { 0.05 } else { mx };
                if !(rnd(ss, base + 63) < pr) {
                    p.alive = false;
                } else {
                    p.t = [tr / pr, tg / pr, tb / pr];
                }
            }
            if !p.alive {
                return;
            }
        }
    }

    fn render_row(&self, y: usize, out: &mut [u8]) {
        let inv = 1.0 / self.spp as f64;
        let cam = &self.cam;
        for x in 0..self.w {
            let mut sum = [0.0f64; 3];
            for s in 0..self.spp {
                let ss = hash32(((y * self.w + x) as u64).wrapping_mul(2654435761).wrapping_add((s as u64).wrapping_mul(2246822519)).wrapping_add(self.seed as u64));
                let fu = (x as f64 + rnd(ss, 0)) / self.w as f64;
                let fv = ((self.h - y) as f64 - rnd(ss, 1)) / self.h as f64;
                let (ox, oy, oz) = (cam[0], cam[1], cam[2]);
                let dx = (cam[3] + fu * cam[6]) + fv * cam[9];
                let dy = (cam[4] + fu * cam[7]) + fv * cam[10];
                let dz = (cam[5] + fu * cam[8]) + fv * cam[11];
                let inr = 1.0 / ((dx * dx + dy * dy) + dz * dz).sqrt();
                let mut p = Path {
                    ray: Ray { o: [ox, oy, oz], d: [dx * inr, dy * inr, dz * inr], tmin: 0.0, tmax: f64::INFINITY },
                    t: [1.0; 3],
                    l: [0.0; 3],
                    p: [0.0; 3],
                    n: [0.0; 3],
                    spec: true,
                    alive: true,
                    front: false,
                };
                self.path_trace(&mut p, ss);
                for c in 0..3 {
                    sum[c] = sum[c] + if p.l[c] > 0.0 { if p.l[c] > 10.0 { 10.0 } else { p.l[c] } } else { 0.0 };
                }
            }
            let o = &mut out[4 * x..4 * x + 4];
            o[0] = tonemap(sum[0] * inv);
            o[1] = tonemap(sum[1] * inv);
            o[2] = tonemap(sum[2] * inv);
            o[3] = 255;
        }
    }
}

fn tonemap(c: f64) -> u8 {
    let x = c * 1.0;
    if !(x > 0.0) {
        return 0;
    }
    if x > 1e100 {
        return 255;
    }
    let y = (x * (2.51 * x + 0.03)) / (x * (2.43 * x + 0.59) + 0.14);
    let yc = if y > 1.0 { 1.0 } else if y > 0.0 { y } else { 0.0 };
    (yc.sqrt() * 255.0 + 0.5) as i64 as u8
}

fn setup_scene(m: &Mesh, b: Bvh) -> Scene {
    let tmat: Vec<usize> = b.ids.iter().map(|&i| m.mat[i as usize]).collect();
    let (mut lights, mut cdf, mut acc) = (Vec::new(), Vec::new(), 0.0f64);
    for k in 0..m.nt {
        let p = &m.pos[9 * k..9 * k + 9];
        let (e1x, e1y, e1z) = (p[3] - p[0], p[4] - p[1], p[5] - p[2]);
        let (e2x, e2y, e2z) = (p[6] - p[0], p[7] - p[1], p[8] - p[2]);
        let (cx, cy, cz) = (e1y * e2z - e1z * e2y, e1z * e2x - e1x * e2z, e1x * e2y - e1y * e2x);
        let da = ((cx * cx + cy * cy) + cz * cz).sqrt();
        if MATS[m.mat[k]].kind == 3 && da > 0.0 {
            let inv = 1.0 / da;
            lights.extend_from_slice(&[p[0], p[1], p[2], e1x, e1y, e1z, e2x, e2y, e2z, (e1y * e2z - e1z * e2y) * inv,
                (e1z * e2x - e1x * e2z) * inv, (e1x * e2y - e1y * e2x) * inv, 0.5 * da, m.mat[k] as f64]);
            acc = acc + 0.5 * da;
            cdf.push(acc);
        }
    }
    let mut bb = [m.pos[0], m.pos[1], m.pos[2], m.pos[0], m.pos[1], m.pos[2]];
    for i in 0..3 * m.nt {
        for a in 0..3 {
            let v = m.pos[3 * i + a];
            if v < bb[a] {
                bb[a] = v;
            }
            if v > bb[3 + a] {
                bb[3 + a] = v;
            }
        }
    }
    let ext = ((bb[3] - bb[0]) + (bb[4] - bb[1])) + (bb[5] - bb[2]);
    let nl = cdf.len();
    Scene { b, tmat, lights, cdf, nl, larea: acc, eps: if ext > 0.0 { ext * 1e-4 } else { 1e-4 }, cam: [0.0; 12], w: 0, h: 0, spp: 1, maxd: 1, seed: 7 }
}

fn fnv1a(p: &[u8]) -> u64 {
    let mut h: u64 = 14695981039346656037;
    for &c in p {
        h = (h ^ c as u64).wrapping_mul(1099511628211);
    }
    h
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() >= 4 && a[1] == "build" {
        let m = load_stl(&a[2]).unwrap_or_else(|| std::process::exit(2));
        let rounds: usize = a[3].parse().unwrap_or(1).max(1);
        let mut best = f64::INFINITY;
        let mut b = None;
        for _ in 0..rounds {
            let t0 = Instant::now();
            let bv = bvh_build(&m);
            let dt = t0.elapsed().as_secs_f64() * 1e3;
            if dt < best {
                best = dt;
            }
            b = Some(bv);
        }
        let b = b.unwrap();
        println!("RESULT arm=rust build_ms={:.3} nodes={} leaves={} depth={} sah={:.6} sah_bits={:016x}", best, b.nodes, b.leaves, b.depth, b.sah, b.sah.to_bits());
        return;
    }
    if a.len() >= 9 && a[1] == "render" {
        let m = load_stl(&a[2]).unwrap_or_else(|| std::process::exit(2));
        let p = |i: usize| -> usize { a[i].parse().unwrap_or(1) };
        let (w, h, spp, maxd, threads) = (p(4), p(5), p(6), p(7), p(8).max(1));
        let t0 = Instant::now();
        let b = bvh_build(&m);
        let build_ms = t0.elapsed().as_secs_f64() * 1e3;
        let mut sc = setup_scene(&m, b);
        sc.w = w;
        sc.h = h;
        sc.spp = spp;
        sc.maxd = maxd;
        sc.cam = camera(w as f64 / h as f64);
        let mut out = vec![0u8; 4 * w * h];
        let t2 = Instant::now();
        if threads <= 1 {
            for (y, row) in out.chunks_mut(4 * w).enumerate() {
                sc.render_row(y, row);
            }
        } else {
            let next = AtomicUsize::new(0);
            let rows: Vec<std::sync::Mutex<&mut [u8]>> = out.chunks_mut(4 * w).map(std::sync::Mutex::new).collect();
            std::thread::scope(|s| {
                for _ in 0..threads {
                    s.spawn(|| loop {
                        let y = next.fetch_add(1, Ordering::Relaxed);
                        if y >= h {
                            break;
                        }
                        let mut row = rows[y].lock().unwrap();
                        sc.render_row(y, &mut row);
                    });
                }
            });
        }
        let render_ms = t2.elapsed().as_secs_f64() * 1e3;
        let _ = std::fs::write(&a[3], &out);
        println!("RESULT arm=rust threads={} build_ms={:.3} render_ms={:.3} fnv={:016x}", threads, build_ms, render_ms, fnv1a(&out));
        return;
    }
    eprintln!("usage: raytrace_rust build <mesh.stl> <rounds> | render <scene.stl> <out.rgba> <w> <h> <spp> <depth> <threads>");
    std::process::exit(2);
}
