// Standalone Rust arm, with no third-party crates.
use std::{env, fs, path::Path, time::Instant};

const N: usize = 1000;
const W: usize = N + 1;
const WORDS: usize = (N + 59) / 60;
const MASK: u64 = (1 << 60) - 1;
const INIT: u32 = 2166136261;
const NEG: i32 = -1_000_000;

fn mix(h: u32, v: u32) -> u32 { (h ^ v).wrapping_mul(16777619) }

fn choose(m: i32, i: i32, d: i32) -> (u8, i32) {
    if m >= i && m >= d { (1, m) } else if i >= d { (2, i) } else { (3, d) }
}

fn smith(q: &[u8], r: &[u8], mut h: u32, tr: &mut [u8]) -> u32 {
    let mut m = [0; W];
    let mut ins = [NEG; W];
    let mut del = [NEG; W];
    let (mut high, mut hi, mut hj, mut hs) = (0, 0, 0, 1);
    for (i, &a) in q.iter().enumerate() {
        let (mut um, mut ui, mut ud) = (0, NEG, NEG);
        let (mut lm, mut li, mut ld) = (um, ui, ud);
        for (j, &b) in r.iter().enumerate() {
            let (md, v) = choose(um, ui, ud);
            (um, ui, ud) = (m[j + 1], ins[j + 1], del[j + 1]);
            let mv = v + if a == b { 2 } else { -3 };
            let (ip, iv) = choose(um - 5, ui - 1, ud - 5);
            let (dp, dv) = choose(lm - 5, li - 5, ld - 1);
            (lm, li, ld) = (mv.max(0), iv, dv);
            (m[j + 1], ins[j + 1], del[j + 1]) = (lm, li, ld);
            tr[(i + 1) * W + j + 1] = (if mv > 0 { md } else { 0 }) | (ip << 2) | (dp << 4);
            let (st, val) = choose(lm, li, ld);
            if val > high { (high, hi, hj, hs) = (val, i + 1, j + 1, st); }
        }
    }
    h = mix(mix(mix(h, high as u32), hi as u32), hj as u32);
    let (mut count, mut cols, mut op) = (0, 0, 0);
    loop {
        let p = (tr[hi * W + hj] >> (2 * (hs - 1))) & 3;
        if p == 0 { break; }
        hi -= (hs != 3) as usize;
        hj -= (hs != 2) as usize;
        let c = if hs == 2 { b'I' } else if hs == 3 { b'D' } else if q[hi] == r[hj] { b'=' } else { b'X' };
        if count != 0 && c != op { h = mix(mix(h, count), op.into()); count = 0; }
        count += 1;
        cols += 1;
        (op, hs) = (c, p);
    }
    if count != 0 { h = mix(mix(h, count), op.into()); }
    mix(mix(mix(h, hi as u32), hj as u32), cols)
}

fn myers(q: &[u8], r: &[u8], h: u32) -> u32 {
    let mut eq = [[0u64; WORDS]; 256];
    for (i, &c) in q.iter().enumerate() { eq[c as usize][i / 60] |= 1 << (i % 60); }
    let (mut pv, mut mv) = ([MASK; WORDS], [0; WORDS]);
    let mut score = N as i32;
    for &c in r {
        let mut hin = 1;
        for (i, &e) in eq[c as usize].iter().enumerate() {
            let (p, m) = (pv[i], mv[i]);
            let (xv, eh) = (e | m, e | (hin < 0) as u64);
            let xh = (((eh & p) + p) ^ p) | eh;
            let (hp, hm) = (m | !(xh | p), p & xh);
            let bit = if i == WORDS - 1 { (N - 1) % 60 } else { 59 };
            let hout = ((hp >> bit) & 1) as i32 - ((hm >> bit) & 1) as i32;
            let (hp, hm) = ((hp << 1) | (hin > 0) as u64, (hm << 1) | (hin < 0) as u64);
            (pv[i], mv[i], hin) = ((hm | !(xv | hp)) & MASK, hp & xv, hout);
        }
        score += hin;
    }
    mix(mix(h, score as u32), N as u32)
}

fn sketch(seq: &[u8], mut h: u32) -> u32 {
    let (mut f, mut r, mut front, mut tail, mut run, mut prev) = (0, 0, 0, 0, 0, -1);
    let mut keys = [0u32; 10];
    let mut positions = [0i32; 10];
    for (i, &s) in seq.iter().enumerate() {
        let c = match s.to_ascii_uppercase() {
            b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3,
            _ => { (f, r, front, tail, run, prev) = (0, 0, 0, 0, 0, -1); continue; }
        };
        f = ((f << 2) | c) & 0x3fffffff;
        r = (r >> 2) | ((3 - c) << 28);
        run += 1;
        if run < 15 { continue; }
        let p = i as i32 - 14;
        let key = f.min(r);
        if front < tail && (positions[front % 10] >> 1) <= p - 10 { front += 1; }
        while front < tail && keys[(tail - 1) % 10] > key { tail -= 1; }
        keys[tail % 10] = key;
        positions[tail % 10] = p * 2 + (r < f) as i32;
        tail += 1;
        let win = positions[front % 10];
        if run >= 24 && win >> 1 != prev {
            prev = win >> 1;
            h = mix(mix(mix(h, prev as u32), keys[front % 10]), (win & 1) as u32);
        }
    }
    h
}

fn fastq(src: &[u8]) -> u32 {
    let mut lines = src.split(|&c| c == b'\n');
    let mut h = INIT;
    for _ in 0..10000 {
        let header = lines.next().unwrap();
        let seq = lines.next().unwrap();
        let sep = lines.next().unwrap();
        let qual = lines.next().unwrap();
        assert!(header.len() >= 2 && header[0] == b'@' && header[1] > 32 && sep == b"+" && seq.len() == N && qual.len() == N);
        assert!(header[1..].iter().all(|c| (32..=126).contains(c)) && seq.iter().all(u8::is_ascii_alphabetic)
                && qual.iter().all(|c| (33..=126).contains(c)));
        h = sketch(seq, mix(mix(mix(mix(h, (header.len() - 1) as u32), N as u32), qual[0].into()), qual[N - 1].into()));
    }
    assert_eq!(lines.next(), Some(&[][..]));
    assert_eq!(lines.next(), None);
    h
}

fn main() {
    let root = env::args_os().nth(1).expect("fixture directory");
    let p = fs::read(Path::new(&root).join("pairs.bin")).unwrap();
    let q = fs::read(Path::new(&root).join("reads.fq")).unwrap();
    assert_eq!(p.len(), 4_000_000);
    let mut trace = vec![0; W * W];
    let s = Instant::now();
    let a = p.chunks_exact(2 * N).take(200).fold(INIT, |h, x| smith(&x[..N], &x[N..], h, &mut trace));
    let t = Instant::now();
    let b = p.chunks_exact(2 * N).fold(INIT, |h, x| myers(&x[..N], &x[N..], h));
    let u = Instant::now();
    let c = fastq(&q);
    let v = Instant::now();
    println!("{} {} {} {a} {b} {c}", (t-s).as_nanos(), (u-t).as_nanos(), (v-u).as_nanos());
}
