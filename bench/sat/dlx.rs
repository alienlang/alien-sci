// Benchmark Algorithm X, using the same index layout and MRV ties as dlx.c.
use std::{env, fs, time::Instant};
const L: usize = 0;
const R: usize = 1;
const U: usize = 2;
const D: usize = 3;
const C: usize = 4;
const S: usize = 6;

type Node = [i32; 7];
struct Instance { p: usize, c: usize, offsets: Vec<usize>, cols: Vec<usize> }

#[inline]
fn get(a: &[Node], i: usize, f: usize) -> usize { a[i][f] as usize }
#[inline]
fn set(a: &mut [Node], i: usize, f: usize, x: usize) { a[i][f] = x as i32; }

fn cover(a: &mut [Node], c: usize) {
    let (l, r) = (get(a, c, L), get(a, c, R));
    set(a, l, R, r); set(a, r, L, l);
    let mut i = get(a, c, D);
    while i != c {
        let mut j = get(a, i, R);
        while j != i {
            let (u, d, h) = (get(a, j, U), get(a, j, D), get(a, j, C));
            set(a, u, D, d); set(a, d, U, u); a[h][S] -= 1;
            j = get(a, j, R);
        }
        i = get(a, i, D);
    }
}

fn uncover(a: &mut [Node], c: usize) {
    let mut i = get(a, c, U);
    while i != c {
        let mut j = get(a, i, L);
        while j != i {
            let (u, d, h) = (get(a, j, U), get(a, j, D), get(a, j, C));
            set(a, u, D, j); set(a, d, U, j); a[h][S] += 1;
            j = get(a, j, L);
        }
        i = get(a, i, U);
    }
    let (l, r) = (get(a, c, L), get(a, c, R));
    set(a, l, R, c); set(a, r, L, c);
}

fn search(a: &mut [Node]) -> u64 {
    let mut c = get(a, 0, R);
    if c == 0 { return 1; }
    let mut h = get(a, c, R);
    while h != 0 && a[c][S] != 0 {
        if a[h][S] < a[c][S] { c = h; }
        h = get(a, h, R);
    }
    if a[c][S] == 0 { return 0; }
    cover(a, c);
    let mut total = 0;
    let mut r = get(a, c, D);
    while r != c {
        let mut j = get(a, r, R);
        while j != r { cover(a, get(a, j, C)); j = get(a, j, R); }
        total += search(a);
        j = get(a, r, L);
        while j != r { uncover(a, get(a, j, C)); j = get(a, j, L); }
        r = get(a, r, D);
    }
    uncover(a, c);
    total
}

fn solve(q: &Instance) -> u64 {
    let mut a = vec![[0; 7]; q.c + q.cols.len() + 1];
    for i in 0..=q.c {
        let l = if i == 0 { q.p } else if i <= q.p { i - 1 } else { i };
        let r = if i < q.p { i + 1 } else if i == q.p { 0 } else { i };
        a[i] = [l as i32, r as i32, i as i32, i as i32, 0, 0, 0];
    }
    let mut i = q.c + 1;
    for (row, w) in q.offsets.windows(2).enumerate() {
        let cols = &q.cols[w[0]..w[1]];
        let base = i;
        for (j, &x) in cols.iter().enumerate() {
            let c = x + 1;
            let u = get(&a, c, U);
            let l = if j == 0 { base + cols.len() - 1 } else { i - 1 };
            let r = if j + 1 == cols.len() { base } else { i + 1 };
            a[i] = [l as i32, r as i32, u as i32, c as i32, c as i32, row as i32, 0];
            set(&mut a, u, D, i); set(&mut a, c, U, i); a[c][S] += 1;
            i += 1;
        }
    }
    search(&mut a)
}

fn main() {
    let s = fs::read_to_string(env::args_os().nth(1).expect("fixture path")).expect("read fixture");
    let mut it = s.split_ascii_whitespace().map(|s| s.parse::<usize>().expect("fixture integer"));
    let mut next = || it.next().expect("complete fixture");
    let n = next();
    let mut qs = Vec::with_capacity(n);
    for _ in 0..n {
        let (p, c, rows, used) = (next(), next(), next(), next());
        let mut offsets = Vec::with_capacity(rows + 1);
        let mut cols = Vec::with_capacity(used);
        offsets.push(0);
        for _ in 0..rows {
            let k = next();
            for _ in 0..k { cols.push(next()); }
            offsets.push(cols.len());
        }
        assert_eq!(cols.len(), used);
        qs.push(Instance { p, c, offsets, cols });
    }
    let start = Instant::now();
    let answers: Vec<_> = qs.iter().map(solve).collect();
    println!("{}\n{}", start.elapsed().as_nanos(), answers.iter().map(u64::to_string).collect::<Vec<_>>().join(" "));
}
