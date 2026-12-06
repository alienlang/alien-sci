// Rust comparison kernel for the lane fixture in scene.aln.
const N: usize = 500;
const LANES: usize = 124;
const STEPS: usize = 500;
const DT: f64 = 1.0 / 60.0;

#[derive(Clone, Copy, Default)]
struct Body {
    x: f64, y: f64, a: f64, vx: f64, vy: f64, w: f64, hx: f64, hy: f64,
    movable: bool,
}
impl Body {
    fn new(x: f64, y: f64, hx: f64, hy: f64, movable: bool, w: f64) -> Self {
        Self { x, y, hx, hy, movable, w, ..Default::default() }
    }
}
#[derive(Clone, Copy, Default)]
struct Bound { x0: f64, x1: f64, y0: f64, y1: f64, id: usize }

fn scene() -> [Body; N] {
    let mut b = [Body::default(); N];
    b[0] = Body::new(992., -0.5, 1000., 0.5, false, 0.);
    b[1] = Body::new(992., 900.5, 1000., 0.5, false, 0.);
    b[2] = Body::new(-8.5, 450., 0.5, 450., false, 0.);
    b[3] = Body::new(1992.5, 450., 0.5, 450., false, 0.);
    for i in 0..LANES {
        let (j, x) = (4 + 4 * i, (8 + 16 * i) as f64);
        b[j] = Body::new(x, 0.5 + 0.3 * (i % 7) as f64, 0.5, 0.5, true, 0.);
        b[j+1] = Body::new(x+3., 400., 0.7, 0.45, true, 0.5 + 0.125 * (i % 9) as f64);
        b[j+2] = Body::new(x+6., 90., 0.5, 0.5, false, 0.);
        b[j+3] = Body::new(x+6., 80., 0.5, 0.5, true, 0.);
    }
    b
}

fn broadphase(b: &[Body; N], ids: &mut [usize; N]) -> usize {
    let mut bounds = [Bound::default(); N];
    for (i, p) in b.iter().enumerate() {
        let (mut x, mut y) = (p.hx, p.hy);
        if p.w != 0. {
            let (c,s) = (p.a.cos().abs(), p.a.sin().abs());
            (x,y) = (c*x+s*y, s*x+c*y);
        }
        bounds[i] = Bound { x0: p.x-x, x1: p.x+x, y0: p.y-y, y1: p.y+y, id: i };
    }
    bounds.sort_unstable_by(|a,c| a.x0.total_cmp(&c.x0).then(a.id.cmp(&c.id)));
    let mut count = 0;
    for (i, a) in bounds.iter().enumerate() {
        for c in &bounds[i+1..] {
            if c.x0 > a.x1 { break; }
            if a.y0 > c.y1 || c.y0 > a.y1 || (!b[a.id].movable && !b[c.id].movable) { continue; }
            let id = if a.id == 0 { c.id } else if c.id == 0 { a.id } else { 0 };
            assert!(id >= 4 && (id-4)%4 == 0, "unexpected contact");
            ids[count] = id;
            count += 1;
        }
    }
    count
}

fn joints(b: &mut [Body; N], position: bool) {
    for i in 0..LANES {
        let a = b[6+4*i];
        let p = &mut b[7+4*i];
        let (x,y) = (p.x-a.x,p.y-a.y);
        if i%2 == 0 {
            let d = (x*x+y*y).sqrt();
            let (nx,ny) = (x/d,y/d);
            if position {
                let e = 0.5*(d-10.);
                p.x -= nx*e; p.y -= ny*e;
            } else {
                let e = nx*p.vx+ny*p.vy;
                p.vx -= nx*e; p.vy -= ny*e;
            }
        } else if position {
            p.x -= 0.5*x; p.y -= 0.5*(y+10.);
        } else {
            p.vx = 0.; p.vy = 0.;
        }
    }
}

fn step(b: &mut [Body; N], cache: &mut [f64; N]) {
    let mut ids = [0; N];
    let mut impulses = [0.; N];
    for p in b.iter_mut() { if p.movable { p.vy += -10.*DT; } }
    let count = broadphase(b, &mut ids);
    let hits = &ids[..count];
    for &i in hits { impulses[i] = cache[i]; b[i].vy += impulses[i]; }
    for _ in 0..8 {
        for &i in hits {
            let old = impulses[i];
            impulses[i] = (old-b[i].vy).max(0.);
            b[i].vy += impulses[i]-old;
        }
        joints(b,false);
    }
    for p in b.iter_mut() { p.x += p.vx*DT; p.y += p.vy*DT; p.a += p.w*DT; }
    for _ in 0..4 {
        for &i in hits { let p = &mut b[i]; p.y += (-0.35*((p.y-0.5)+0.002)).clamp(0.,0.2); }
        joints(b,true);
    }
    *cache = impulses;
}

fn main() {
    let mut b = scene();
    let mut cache = [0.; N];
    for _ in 0..STEPS { step(&mut b, &mut cache); }
    let mut h = 0_u32;
    for p in b {
        for x in [p.x,p.y,p.a,p.vx,p.vy,p.w] {
            let q = (x*1000000. + 0.5_f64.copysign(x)) as i64;
            h = h.wrapping_mul(65599).wrapping_add(q as u32);
        }
    }
    println!("CHECKSUM={h} BODY_COUNT={N} STEPS={STEPS}");
}
