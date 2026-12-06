//! Specialized reference kernels for the CP benchmark (standard library only).
use std::{env, fs};

const MASK: u32 = (1 << 30) - 1;

fn mix(h: u32, x: i32) -> u32 {
    (h ^ (x + 17) as u32).wrapping_mul(65599) & MASK
}

fn box_of(i: usize) -> usize {
    3 * (i / 27) + i % 9 / 3
}

fn sudoku(x: &mut [i32; 81], r: &mut [u32; 9], c: &mut [u32; 9], b: &mut [u32; 9]) -> bool {
    let (mut v, mut best, mut options) = (81, 10, 0);
    for (i, &value) in x.iter().enumerate() {
        if value != 0 { continue; }
        let m = 511 & !(r[i / 9] | c[i % 9] | b[box_of(i)]);
        let count = m.count_ones();
        if count == 0 { return false; }
        if count < best { (v, best, options) = (i, count, m); }
    }
    if v == 81 { return true; }
    let (rr, cc, bb) = (v / 9, v % 9, box_of(v));
    while options != 0 {
        let bit = options & options.wrapping_neg();
        options ^= bit;
        x[v] = (bit.trailing_zeros() + 1) as i32;
        r[rr] ^= bit;
        c[cc] ^= bit;
        b[bb] ^= bit;
        if sudoku(x, r, c, b) { return true; }
        r[rr] ^= bit;
        c[cc] ^= bit;
        b[bb] ^= bit;
        x[v] = 0;
    }
    false
}

fn sudokus() {
    let data = fs::read_to_string("bench/cp/sudoku.txt").expect("Sudoku corpus");
    assert_eq!(data.lines().count(), 200);
    let mut h = 1;
    for puzzle in data.lines() {
        let p = puzzle.as_bytes();
        assert_eq!(p.len(), 81);
        let (mut x, mut r, mut c, mut b) = ([0; 81], [0; 9], [0; 9], [0; 9]);
        for i in 0..81 {
            assert!(p[i].is_ascii_digit());
            x[i] = (p[i] - b'0') as i32;
            if x[i] != 0 {
                let bit = 1 << (x[i] - 1);
                r[i / 9] |= bit;
                c[i % 9] |= bit;
                b[box_of(i)] |= bit;
            }
        }
        assert!(sudoku(&mut x, &mut r, &mut c, &mut b));
        for i in 0..81 {
            assert!((1..=9).contains(&x[i]) && (p[i] == b'0' || (p[i] - b'0') as i32 == x[i]));
            for j in 0..i {
                assert!(x[i] != x[j] || (i / 9 != j / 9 && i % 9 != j % 9 && box_of(i) != box_of(j)));
            }
            h = mix(h, x[i]);
        }
    }
    println!("sudoku 200 {h}");
}

fn verify_queens(x: &[i32]) {
    for i in 0..x.len() {
        assert!((0..x.len() as i32).contains(&x[i]));
        for j in 0..i { assert!(x[i] != x[j] && (x[i] - x[j]).abs() != (i - j) as i32); }
    }
}

fn enum_queens(x: &mut [i32; 11], i: usize, rows: u32, left: u32, right: u32, tally: &mut (u32, u32)) {
    if i == x.len() {
        verify_queens(x);
        let h = x.iter().copied().fold(1, mix);
        *tally = (tally.0 + 1, tally.1.wrapping_add(h) & MASK);
        return;
    }
    let mut options = 2047 & !(rows | left | right);
    while options != 0 {
        let bit = options & options.wrapping_neg();
        options ^= bit;
        x[i] = bit.trailing_zeros() as i32;
        enum_queens(x, i + 1, rows | bit, (left | bit) << 1, (right | bit) >> 1, tally);
    }
}

fn queens() {
    let x: Vec<i32> = (1..100).step_by(2).chain((0..100).step_by(2)).collect();
    verify_queens(&x);
    let mut tally = (0, 0);
    enum_queens(&mut [0; 11], 0, 0, 0, 0, &mut tally);
    assert_eq!(tally.0, 2680);
    println!("queens 100 {} {}", tally.0, tally.1);
}

fn jobs() {
    let mut h = 1;
    for i in 0..200 {
        let (a, b, c, d) = (1 + i % 3, 1 + i / 3 % 3, 1 + i / 9 % 3, 1 + i / 27 % 3);
        let mut best = 11;
        for w in 0..=6 {
            for x in w + a..=6 {
                for y in 0..=6 {
                    for z in y + c..=6 {
                        let end = (x + b).max(z + d);
                        if end < best && (w + a <= z || z + d <= w) && (x + b <= y || y + c <= x) {
                            best = end;
                        }
                    }
                }
            }
        }
        assert!(best <= 10);
        h = mix(h, best);
    }
    println!("job 200 {h}");
}

fn main() {
    match env::args().nth(1).as_deref() {
        Some("sudoku") => sudokus(),
        Some("queens") => queens(),
        Some("job") => jobs(),
        _ => panic!("unknown CP workload"),
    }
}
