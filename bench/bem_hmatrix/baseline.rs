//! Native binary64 baseline: exact panel kernels, certified ACA, and column LU.
#![allow(unused_mut, unused_parens)]
use std::time::Instant;
struct Block { r0:i64, c0:i64, nr:i64, nc:i64, rank:i64, uv:Vec<f64> }
struct Triple { val:f64, gx:f64, gy:f64 }
#[inline] fn absi(a:i64)->i64 { a.abs() }
#[inline] fn absd(a:f64)->f64 { a.abs() }
#[inline] fn mini(a:i64,b:i64)->i64 { a.min(b) }
#[inline] fn maxi(a:i64,b:i64)->i64 { a.max(b) }
// Match the bounded square-root fast path, falling back near exponent extremes.
fn fast_hypot(x: f64, y: f64) -> f64 {
    let ss = x * x + y * y;
    if ss > 1e-290 && ss < 1e290 { ss.sqrt() } else { x.hypot(y) }
}
fn newv(n:i64)->Vec<f64> { vec![0.0;n as usize] }
fn newi(n:i64)->Vec<i64> { vec![0;n as usize] }
fn trim(a:&[f64],n:i64)->Vec<f64> { a[..n as usize].to_vec() }
fn dropv(a:Vec<f64>) { drop(a); }
fn dropi(a:Vec<i64>) { drop(a); }
fn addblock(h:&mut Vec<Block>,r0:i64,c0:i64,nr:i64,nc:i64,rank:i64,uv:Vec<f64>) {
    h.push(Block{r0,c0,nr,nc,rank,uv});
}
fn dotat(a:&[f64],ai:i64,b:&[f64],bi:i64,n:i64)->f64 {
    let (a,b) = (&a[ai as usize..(ai+n) as usize],&b[bi as usize..(bi+n) as usize]);
    a.iter().zip(b).fold(0.0, |s,(x,y)| s + x*y)
}
fn axpyat(y:&mut [f64],yi:i64,a:&[f64],ai:i64,n:i64,c:f64) {
    let (y,a) = (&mut y[yi as usize..(yi+n) as usize],&a[ai as usize..(ai+n) as usize]);
    y.iter_mut().zip(a).for_each(|(u,v)| *u += c * v);
}
fn make3(val:f64,gx:f64,gy:f64)->Triple { Triple{val,gx,gy} }

// Exact analytic single-layer kernel at dyadic on-line panel centers.
fn kernel_row(n: i64) -> Vec<f64> {
    let mut row: Vec<f64> = newv(n);
    let mut h: f64 = (1.0 / ((n) as f64));
    for i in 0..n {
        let mut x: f64 = (((i) as f64) * h);
        let mut u: f64 = (x + (0.5 * h));
        let mut v: f64 = (x - (0.5 * h));
        row[(i) as usize] = ((-0.15915494309189535) * (((u * (absd(u)).ln()) - (v * (absd(v)).ln())) - h));
    }
    return row;
}

// One output of the rank-major [column factor, row factor] product.
fn factor(uv: &[f64], nr: i64, nc: i64, i: i64, j: i64, rank: i64) -> f64 {
    let mut s: f64 = 0.0;
    for k in 0..rank {
        let mut off: i64 = (k * (nr + nc));
        s += (uv[((off + i)) as usize] * uv[(((off + nr) + j)) as usize]);
    }
    return s;
}

// Verifies the relative Frobenius error using a scaled sum of squares.
fn certificate(row: &[f64], uv: &[f64], r0: i64, c0: i64, nr: i64, nc: i64, rank: i64) -> bool {
    let mut a: f64 = 0.0;
    let mut a2: f64 = 0.0;
    let mut b: f64 = 0.0;
    let mut b2: f64 = 0.0;
    for i in 0..nr {
        for j in 0..nc {
            let mut v: f64 = row[(absi(((r0 + i) - (c0 + j)))) as usize];
            let mut av: f64 = absd(v);
            let mut bv: f64 = absd((v - factor(uv, nr, nc, i, j, rank)));
            if av > a {
                let mut ua: f64 = (a / av);
                a2 = (1.0 + (a2 * (ua * ua)));
                a = av;
            } else if av != 0.0 {
                let mut fa: f64 = (av / a);
                a2 += (fa * fa);
            }
            if bv > b {
                let mut ub: f64 = (b / bv);
                b2 = (1.0 + (b2 * (ub * ub)));
                b = bv;
            } else if bv != 0.0 {
                let mut fb: f64 = (bv / b);
                b2 += (fb * fb);
            }
        }
    }
    return ((b == 0.0) || ((a > 0.0) && (((b / a) * ((b2 / a2)).sqrt()) <= 1e-08)));
}

// Partially pivoted cross; zero rank or failed norm test requests dense storage.
fn aca(row: &[f64], r0: i64, c0: i64, nr: i64, nc: i64, cap: i64) -> Vec<f64> {
    let mut stride: i64 = (nr + nc);
    let mut uv: Vec<f64> = newv((stride * cap));
    let mut used: Vec<i64> = newi(nr);
    let mut rank: i64 = 0;
    let mut i: i64 = 0;
    let mut first: f64 = 0.0;
    let mut keep: i64 = 0;
    while rank < cap {
        let mut off: i64 = (stride * rank);
        let mut jmax: i64 = 0;
        let mut mag: f64 = 0.0;
        for j in 0..nc {
            let mut v: f64 = (row[(absi(((r0 + i) - (c0 + j)))) as usize] - factor(&uv, nr, nc, i, j, rank));
            uv[(((off + nr) + j)) as usize] = v;
            if absd(v) > mag {
                mag = absd(v);
                jmax = j;
            }
        }
        if mag == 0.0 {
            if (rank > 0) && certificate(row, &uv, r0, c0, nr, nc, rank) {
                keep = rank;
            }
            break;
        }
        let mut pivot: f64 = uv[(((off + nr) + jmax)) as usize];
        used[(i) as usize] = 1;
        let mut next_i: i64 = (-1);
        let mut nextmag: f64 = 0.0;
        for q in 0..nr {
            let mut w: f64 = (row[(absi(((r0 + q) - (c0 + jmax)))) as usize] - factor(&uv, nr, nc, q, jmax, rank));
            uv[((off + q)) as usize] = w;
            if (used[(q) as usize] == 0) && (absd(w) > nextmag) {
                nextmag = absd(w);
                next_i = q;
            }
        }
        for j in 0..nc {
            uv[(((off + nr) + j)) as usize] /= pivot;
        }
        rank += 1;
        if rank == 1 {
            first = mag;
        }
        let mut stop: bool = ((rank == cap) || (next_i < 0));
        if (stop || ((mag / first) < 8e-08)) && certificate(row, &uv, r0, c0, nr, nc, rank) {
            keep = rank;
            break;
        }
        if stop {
            break;
        }
        i = next_i;
    }
    let mut result: Vec<f64> = trim(&uv, (keep * stride));
    dropv(uv);
    dropi(used);
    return result;
}

// Geometric split; dyadic points are already in their spatial-median order.
fn tree(row: &[f64], out: &mut Vec<Block>, r0: i64, c0: i64, nr: i64, nc: i64) {
    let mut gap: i64 = maxi(0, maxi((c0 - ((r0 + nr) - 1)), (r0 - ((c0 + nc) - 1))));
    let mut far: bool = ((gap > 0) && (mini((nr - 1), (nc - 1)) <= gap));
    if far || ((nr <= 16) && (nc <= 16)) {
        let mut cap: i64 = mini(32, (((nr * nc) - 1) / (nr + nc)));
        if far && (cap > 0) {
            let mut uv: Vec<f64> = aca(row, r0, c0, nr, nc, cap);
            if (uv.len() as i64) != 0 {
                addblock(out, r0, c0, nr, nc, ((uv.len() as i64) / (nr + nc)), uv);
                return;
            }
            dropv(uv);
        }
        let mut dense: Vec<f64> = newv((nr * nc));
        for i in 0..nr {
            for j in 0..nc {
                dense[(((i * nc) + j)) as usize] = row[(absi(((r0 + i) - (c0 + j)))) as usize];
            }
        }
        addblock(out, r0, c0, nr, nc, (-1), dense);
    } else if (nr > 16) && ((nc <= 16) || (nr >= nc)) {
        let mut a: i64 = (nr / 2);
        addblock(out, r0, c0, nr, nc, (-2), newv(0));
        tree(row, out, r0, c0, a, nc);
        tree(row, out, (r0 + a), c0, (nr - a), nc);
    } else {
        let mut b: i64 = (nc / 2);
        addblock(out, r0, c0, nr, nc, (-3), newv(0));
        tree(row, out, r0, c0, nr, b);
        tree(row, out, r0, (c0 + b), nr, (nc - b));
    }
}

// Applies dense leaves with contiguous dots and ACA leaves as UV, never expanding them.
fn multiply(h: &[Block], x: &[f64], n: i64) -> Vec<f64> {
    let mut out: Vec<f64> = newv(n);
    for k in 0..(h.len() as i64) {
        let mut b: &Block = &h[(k) as usize];
        if b.rank == (-1) {
            for i in 0..b.nr {
                out[((b.r0 + i)) as usize] += dotat(&b.uv, (i * b.nc), x, b.c0, b.nc);
            }
        } else if b.rank > 0 {
            for j in 0..b.rank {
                let mut base: i64 = (j * (b.nr + b.nc));
                let mut z: f64 = dotat(&b.uv, (base + b.nr), x, b.c0, b.nc);
                axpyat(&mut out, b.r0, &b.uv, base, b.nr, z);
            }
        }
    }
    return out;
}

// Constant-panel exact double layer and Cartesian target derivatives.
fn panel(a: &[f64], j: i64, x: f64, y: f64, selfp: bool) -> Triple {
    let mut q: i64 = (2 * j);
    let mut b: i64 = (2 * ((j + 1) % 256));
    let mut dx: f64 = (a[(b) as usize] - a[(q) as usize]);
    let mut dy: f64 = (a[((b + 1)) as usize] - a[((q + 1)) as usize]);
    let mut ell: f64 = fast_hypot(dx, dy);
    let mut tx: f64 = (dx / ell);
    let mut ty: f64 = (dy / ell);
    let mut px: f64 = (x - a[(q) as usize]);
    let mut py: f64 = (y - a[((q + 1)) as usize]);
    let mut h: f64 = (if selfp { 0.0 } else { (((px * dy) - (py * dx)) / ell) });
    let mut u: f64 = ((px * tx) + (py * ty));
    let mut v: f64 = (((x - a[(b) as usize]) * tx) + ((y - a[((b + 1)) as usize]) * ty));
    let mut p: f64 = fast_hypot(u, h);
    let mut qd: f64 = fast_hypot(v, h);
    let mut d: f64 = (if h == 0.0 { 0.0 } else { (0.15915494309189535 * ((h * ell)).atan2(((h * h) + (u * v)))) });
    let mut scale: f64 = (0.15915494309189535 * ((ell / p) / qd));
    let mut ua: f64 = (u / p);
    let mut vb: f64 = (v / qd);
    let mut ha: f64 = (h / p);
    let mut hb: f64 = (h / qd);
    let mut dt: f64 = ((-scale) * ((ua * hb) + (ha * vb)));
    let mut dn: f64 = (scale * ((ua * vb) - (ha * hb)));
    return make3(d, ((tx * dt) + (ty * dn)), ((ty * dt) - (tx * dn)));
}

// Left-looking partial-pivot LU, with columns indexed in original row order.
fn lu(a: &[f64], rhs: &mut [f64], n: i64) -> Vec<f64> {
    let mut lm: Vec<f64> = newv((n * n));
    let mut um: Vec<f64> = newv((n * n));
    let mut piv: Vec<i64> = newi(n);
    let mut used: Vec<i64> = newi(n);
    let mut col: Vec<f64> = newv(n);
    let mut x: Vec<f64> = newv(n);
    for j in 0..n {
        for i in 0..n {
            col[(i) as usize] = a[(((i * n) + j)) as usize];
        }
        for k in 0..j {
            let mut b: f64 = col[(piv[(k) as usize]) as usize];
            if b != 0.0 {
                axpyat(&mut col, 0, &lm, (k * n), n, (-b));
            }
        }
        let mut p: i64 = (-1);
        let mut best: f64 = 0.0;
        for i in 0..n {
            let mut c: f64 = absd(col[(i) as usize]);
            if (used[(i) as usize] == 0) && ((p < 0) || (c > best)) {
                p = i;
                best = c;
            }
        }
        piv[(j) as usize] = p;
        used[(p) as usize] = 1;
        for i in 0..(j + 1) {
            let mut r: i64 = piv[(i) as usize];
            um[(((j * n) + i)) as usize] = col[(r) as usize];
            col[(r) as usize] = 0.0;
        }
        let mut inv: f64 = (1.0 / um[(((j * n) + j)) as usize]);
        for i in 0..n {
            lm[(((j * n) + i)) as usize] = (col[(i) as usize] * inv);
        }
    }
    for k in 0..n {
        let mut s: f64 = rhs[(piv[(k) as usize]) as usize];
        x[(k) as usize] = s;
        axpyat(rhs, 0, &lm, (k * n), n, (-s));
    }
    for j in ((-1)+1..(n - 1)+1).rev() {
        let mut d: f64 = (x[(j) as usize] / um[(((j * n) + j)) as usize]);
        x[(j) as usize] = d;
        axpyat(&mut x, 0, &um, (j * n), j, (-d));
    }
    dropv(lm);
    dropv(um);
    dropv(col);
    dropi(piv);
    dropi(used);
    return x;
}

// Computes the complete direct double-layer assembly, solve and target evaluations.
fn solve(a: &[f64]) -> Vec<f64> {
    let mut n: i64 = 256;
    let mut mat: Vec<f64> = newv((n * n));
    let mut rhs: Vec<f64> = newv(n);
    for i in 0..n {
        let mut b: i64 = (2 * ((i + 1) % n));
        let mut x: f64 = (0.5 * (a[((2 * i)) as usize] + a[(b) as usize]));
        let mut y: f64 = (0.5 * (a[(((2 * i) + 1)) as usize] + a[((b + 1)) as usize]));
        rhs[(i) as usize] = ((1.0 + x) + (0.5 * ((x * x) - (y * y))));
        for j in 0..n {
            let mut ent: Triple = panel(a, j, x, y, (i == j));
            mat[(((i * n) + j)) as usize] = (ent.val - (if i == j { 0.5 } else { 0.0 }));
        }
    }
    let mut density: Vec<f64> = lu(&mat, &mut rhs, n);
    let mut out: Vec<f64> = newv(600);
    for i in 0..200 {
        let mut tx: f64 = ((-0.59375) + (0.0625 * (((i % 20)) as f64)));
        let mut ty: f64 = ((-0.5625) + (0.125 * (((i / 20)) as f64)));
        for j in 0..n {
            let mut d: Triple = panel(a, j, tx, ty, false);
            let mut v: f64 = density[(j) as usize];
            out[((3 * i)) as usize] += (v * d.val);
            out[(((3 * i) + 1)) as usize] += (v * d.gx);
            out[(((3 * i) + 2)) as usize] += (v * d.gy);
        }
    }
    dropv(density);
    dropv(mat);
    dropv(rhs);
    return out;
}

// Generates the same exactly representable geometry as the Alien fixture.
fn square() -> Vec<f64> {
    let mut a: Vec<f64> = newv(512);
    for i in 0..256 {
        let mut side: i64 = (i / 64);
        let mut v: f64 = (((((i % 64)) as f64) * 0.03125) - 1.0);
        if side == 0 {
            a[((2 * i)) as usize] = v;
            a[(((2 * i) + 1)) as usize] = (-1.0);
        } else if side == 1 {
            a[((2 * i)) as usize] = 1.0;
            a[(((2 * i) + 1)) as usize] = v;
        } else if side == 2 {
            a[((2 * i)) as usize] = (-v);
            a[(((2 * i) + 1)) as usize] = 1.0;
        } else {
            a[((2 * i)) as usize] = (-1.0);
            a[(((2 * i) + 1)) as usize] = (-v);
        }
    }
    return a;
}

// Fixed signal avoids arithmetic library dependencies in the input itself.
fn signal(n: i64) -> Vec<f64> {
    let mut a: Vec<f64> = newv(n);
    for i in 0..n {
        a[(i) as usize] = ((((1 + ((i * 37) % 101))) as f64) * 0.03125);
    }
    return a;
}

fn build(row:&[f64])->Vec<Block> {
    let mut h=Vec::with_capacity(64);
    tree(row,&mut h,0,0,row.len() as i64,row.len() as i64);
    h
}
fn mv50(h:&[Block],x:&mut [f64],n:i64)->Vec<f64> {
    let mut out=Vec::new();
    for i in 0..n {
        x[0]=i as f64*0.03125;
        out=multiply(h,x,x.len() as i64);
    }
    out
}
fn quant(v:f64,n:usize)->i64 {
    let z=v*1e7/n as f64;
    (z + if z < 0.0 { -0.5 } else { 0.5 }) as i64
}
fn report(t:f64,v:&[f64]) {
    let (mut a,mut b,mut c)=(0.0,0.0,0.0);
    for (i,&d) in v.iter().enumerate() {
        assert!(d.is_finite());
        a+=d;
        b+=d*(1+i%101) as f64;
        c+=d*d;
    }
    println!("{:.9} {}:{}:{}",t,quant(a,v.len()),quant(b,v.len()),quant(c,v.len()));
}
fn main() {
    let args:Vec<String>=std::env::args().collect();
    if args.len()!=2 { std::process::exit(2); }
    let (t,out)=match args[1].as_str() {
        "solve" => {
            let a=square();
            drop(solve(&a)); drop(solve(&a));
            let start=Instant::now();
            let v=solve(&a);
            (start.elapsed().as_secs_f64()*1000.0,v)
        },
        "build" => {
            let row=kernel_row(1024);
            let x=signal(1024);
            drop(build(&row)); drop(build(&row));
            let start=Instant::now();
            let h=build(&row);
            (start.elapsed().as_secs_f64()*1000.0,multiply(&h,&x,1024))
        },
        "matvec" => {
            let h=build(&kernel_row(1024));
            let mut x=signal(1024);
            drop(mv50(&h,&mut x,20));
            let start=Instant::now();
            let v=mv50(&h,&mut x,50);
            (start.elapsed().as_secs_f64()*1000.0,v)
        },
        _ => std::process::exit(2),
    };
    report(t,&out);
}
