// Deterministic Rust comparator for the search in bench/sat/README.md.
// The long-clause arena stores [length, flags, forwarding offset, literals...].
use std::{env, fs, process, time::Instant};

const NONE: i32 = -1;
const HDR: usize = 3;
type Watch = (usize, usize);

struct Solver {
    n: usize,
    val: Vec<i8>,
    bins: Vec<Vec<usize>>,
    watches: Vec<Vec<Watch>>,
    arena: Vec<i32>,
    level: Vec<usize>,
    reason: Vec<i32>,
    phase: Vec<usize>,
    seen: Vec<bool>,
    trail: Vec<usize>,
    limits: Vec<usize>,
    qhead: usize,
    activity: Vec<u32>,
    increment: u32,
    heap: Vec<usize>,
    position: Vec<usize>,
    learnt: Vec<usize>,
    clear: Vec<usize>,
    stack: Vec<usize>,
    stamps: Vec<usize>,
    conflict_pair: [usize; 2],
    conflicts: usize,
    decisions: usize,
    props: usize,
    restarts: usize,
    reductions: usize,
    deleted: usize,
}

impl Solver {
    fn new(n: usize) -> Self {
        let nv = n + 1;
        let lits = 2 * nv;
        Self {
            n, val: vec![0; lits], bins: vec![Vec::new(); lits], watches: vec![Vec::new(); lits],
            arena: Vec::new(), level: vec![0; nv], reason: vec![NONE; nv], phase: vec![1; nv],
            seen: vec![false; nv], trail: Vec::with_capacity(nv), limits: Vec::with_capacity(nv), qhead: 0,
            activity: vec![0; nv], increment: 4096, heap: Vec::with_capacity(nv), position: vec![usize::MAX; nv],
            learnt: Vec::with_capacity(nv), clear: Vec::with_capacity(nv), stack: Vec::with_capacity(nv),
            stamps: vec![0; nv], conflict_pair: [0; 2], conflicts: 0, decisions: 0, props: 0,
            restarts: 0, reductions: 0, deleted: 0,
        }
    }

    fn place(&mut self, i: usize, v: usize) {
        self.heap[i] = v;
        self.position[v] = i;
    }

    fn up(&mut self, mut i: usize, v: usize) {
        while i > 0 {
            let p = (i - 1) / 2;
            let x = self.heap[p];
            if self.activity[x] >= self.activity[v] { break; }
            self.place(i, x);
            i = p;
        }
        self.place(i, v);
    }

    fn insert(&mut self, v: usize) {
        let i = self.heap.len();
        self.heap.push(v);
        self.up(i, v);
    }

    fn pop(&mut self) -> Option<usize> {
        let v = *self.heap.first()?;
        let last = self.heap.pop().unwrap();
        self.position[v] = usize::MAX;
        if !self.heap.is_empty() {
            let mut i = 0;
            while i * 2 + 1 < self.heap.len() {
                let mut c = i * 2 + 1;
                if c + 1 < self.heap.len() && self.activity[self.heap[c + 1]] > self.activity[self.heap[c]] { c += 1; }
                let x = self.heap[c];
                if self.activity[x] <= self.activity[last] { break; }
                self.place(i, x);
                i = c;
            }
            self.place(i, last);
        }
        Some(v)
    }

    fn enqueue(&mut self, lit: usize, why: i32) {
        let v = lit / 2;
        self.val[lit] = 1;
        self.val[lit ^ 1] = -1;
        self.level[v] = self.limits.len();
        self.reason[v] = why;
        self.trail.push(lit);
    }

    fn retract(&mut self, level: usize) {
        if self.limits.len() <= level { return; }
        let stop = self.limits[level];
        while self.trail.len() > stop {
            let l = self.trail.pop().unwrap();
            let v = l / 2;
            self.val[l] = 0;
            self.val[l ^ 1] = 0;
            self.phase[v] = l & 1;
            if self.position[v] == usize::MAX { self.insert(v); }
        }
        self.limits.truncate(level);
        self.qhead = stop;
    }

    fn attach(&mut self, cr: usize, a: usize, b: usize) {
        self.watches[a ^ 1].push((cr, b));
        self.watches[b ^ 1].push((cr, a));
    }

    fn binary(&mut self, a: usize, b: usize) {
        self.bins[a ^ 1].push(b);
        self.bins[b ^ 1].push(a);
    }

    fn install(&mut self, flat: &[i32]) -> bool {
        let mut mark = vec![0; self.n + 1];
        let mut last = vec![0; self.n + 1];
        let mut occurs = vec![false; self.n + 1];
        let mut row = Vec::with_capacity(self.n);
        let mut unsat = false;
        for (id, raw) in flat.split_inclusive(|&x| x == 0).enumerate() {
            let stamp = id + 1;
            let mut taut = false;
            row.clear();
            for &x in &raw[..raw.len() - 1] {
                let v = x.unsigned_abs() as usize;
                let l = 2 * v + usize::from(x < 0);
                if mark[v] == stamp { taut |= last[v] != l; }
                else { mark[v] = stamp; last[v] = l; row.push(l); }
            }
            if taut { continue; }
            for &l in &row { occurs[l / 2] = true; }
            match row.as_slice() {
                [] => unsat = true,
                &[l] => match self.val[l] { 0 => self.enqueue(l, NONE), -1 => unsat = true, _ => {} },
                &[a, b] => self.binary(a, b),
                _ => {
                    let cr = self.arena.len();
                    self.arena.extend([row.len() as i32, 0, 0]);
                    self.arena.extend(row.iter().map(|&l| l as i32));
                    self.attach(cr, row[0], row[1]);
                }
            }
        }
        for (v, present) in occurs.into_iter().enumerate().skip(1) {
            if present { self.insert(v); }
        }
        unsat
    }

    fn propagate(&mut self) -> i32 {
        while self.qhead < self.trail.len() {
            let p = self.trail[self.qhead];
            self.qhead += 1;
            self.props += 1;
            let f = p ^ 1;
            for i in 0..self.bins[p].len() {
                let x = self.bins[p][i];
                match self.val[x] {
                    -1 => { self.conflict_pair = [f, x]; return -2; }
                    0 => self.enqueue(x, -2 - f as i32),
                    _ => {}
                }
            }
            let mut i = 0;
            while i < self.watches[p].len() {
                let (c, block) = self.watches[p][i];
                if self.val[block] == 1 { i += 1; continue; }
                let base = c + HDR;
                let a = self.arena[base] as usize;
                let b = self.arena[base + 1] as usize;
                let other = a ^ b ^ f;
                if self.val[other] != 1 {
                    if let Some(j) = (base + 2..base + self.arena[c] as usize).find(|&j| self.val[self.arena[j] as usize] != -1) {
                        let next = self.arena[j] as usize;
                        self.arena.swap(base + usize::from(a != f), j);
                        self.watches[next ^ 1].push((c, other));
                        self.watches[p].swap_remove(i);
                        continue;
                    }
                    if self.val[other] == -1 { self.watches[p][i].1 = other; return c as i32; }
                    self.enqueue(other, c as i32);
                }
                self.watches[p][i].1 = other;
                i += 1;
            }
        }
        NONE
    }

    fn visit(&mut self, lit: usize, paths: &mut usize) {
        let v = lit / 2;
        let lev = self.level[v];
        if lev == 0 || self.seen[v] { return; }
        self.seen[v] = true;
        self.activity[v] += self.increment;
        if self.position[v] != usize::MAX { self.up(self.position[v], v); }
        if lev == self.limits.len() { *paths += 1; } else { self.learnt.push(lit); }
    }

    fn antecedent_len(&self, r: i32) -> usize {
        if r < 0 { 1 } else { self.arena[r as usize] as usize }
    }

    fn antecedent(&self, r: i32, j: usize) -> usize {
        if r < 0 { (-2 - r) as usize } else { self.arena[r as usize + HDR + j] as usize }
    }

    fn redundant(&mut self, lit: usize, mask: u32) -> bool {
        let top = self.clear.len();
        self.stack.clear();
        self.stack.push(lit);
        while let Some(q) = self.stack.pop() {
            let r = self.reason[q / 2];
            for j in 0..self.antecedent_len(r) {
                let l = self.antecedent(r, j);
                let v = l / 2;
                if v == q / 2 || self.seen[v] || self.level[v] == 0 { continue; }
                if self.reason[v] != NONE && mask & (1 << (self.level[v] & 31)) != 0 {
                    self.seen[v] = true;
                    self.clear.push(l);
                    self.stack.push(l);
                } else {
                    for l in self.clear.drain(top..) { self.seen[l / 2] = false; }
                    return false;
                }
            }
        }
        true
    }

    fn analyze(&mut self, conflict: i32) -> (usize, usize) {
        self.learnt.clear();
        self.learnt.push(0);
        let mut paths = 0;
        if conflict >= 0 {
            for i in 0..self.antecedent_len(conflict) { self.visit(self.antecedent(conflict, i), &mut paths); }
        } else {
            self.visit(self.conflict_pair[0], &mut paths);
            self.visit(self.conflict_pair[1], &mut paths);
        }
        let mut index = self.trail.len();
        loop {
            index -= 1;
            let p = self.trail[index];
            let v = p / 2;
            if !self.seen[v] { continue; }
            self.seen[v] = false;
            paths -= 1;
            if paths == 0 { self.learnt[0] = p ^ 1; break; }
            let r = self.reason[v];
            for i in 0..self.antecedent_len(r) {
                let q = self.antecedent(r, i);
                if q / 2 != v { self.visit(q, &mut paths); }
            }
        }
        let mask = self.learnt[1..].iter().fold(0, |m, &l| m | 1 << (self.level[l / 2] & 31));
        self.clear.clear();
        self.clear.extend_from_slice(&self.learnt);
        let mut end = 1;
        for i in 1..self.learnt.len() {
            let l = self.learnt[i];
            if self.reason[l / 2] == NONE || !self.redundant(l, mask) { self.learnt[end] = l; end += 1; }
        }
        self.learnt.truncate(end);
        for &l in &self.clear { self.seen[l / 2] = false; }
        let mut bt = 0;
        if end > 1 {
            let mut hi = 1;
            for i in 2..end {
                if self.level[self.learnt[i] / 2] > self.level[self.learnt[hi] / 2] { hi = i; }
            }
            self.learnt.swap(1, hi);
            bt = self.level[self.learnt[1] / 2];
        }
        let mut lbd = 0;
        for &l in &self.learnt {
            let level = self.level[l / 2];
            if self.stamps[level] != self.conflicts { self.stamps[level] = self.conflicts; lbd += 1; }
        }
        (bt, lbd)
    }

    fn learn(&mut self, lbd: usize) {
        let a = self.learnt[0];
        match self.learnt.len() {
            1 => self.enqueue(a, NONE),
            2 => { let b = self.learnt[1]; self.binary(a, b); self.enqueue(a, -2 - b as i32); }
            n => {
                let c = self.arena.len();
                self.arena.extend([n as i32, ((lbd << 2) | 2) as i32, 0]);
                self.arena.extend(self.learnt.iter().map(|&l| l as i32));
                self.attach(c, a, self.learnt[1]);
                self.enqueue(a, c as i32);
            }
        }
        self.increment += self.increment / 19;
        if self.increment > 67_108_864 {
            self.increment >>= 14;
            for a in &mut self.activity { *a >>= 14; }
        }
    }

    fn bucket(&self, c: usize) -> Option<usize> {
        let flags = self.arena[c + 1];
        let lbd = flags >> 2;
        if flags & 3 != 2 || lbd <= 2 { return None; }
        for &l in &self.arena[c + HDR..c + HDR + 2] {
            let x = l as usize;
            if self.val[x] == 1 && self.reason[x / 2] == c as i32 { return None; }
        }
        Some((lbd as usize).min(63))
    }

    fn reduce(&mut self) {
        let mut buckets = [0; 64];
        let mut c = 0;
        while c < self.arena.len() {
            if let Some(b) = self.bucket(c) { buckets[b] += 1; }
            c += HDR + self.arena[c] as usize;
        }
        let mut target = buckets.iter().sum::<usize>() / 2;
        let mut limit = 63;
        while limit > 2 && buckets[limit] <= target { target -= buckets[limit]; limit -= 1; }
        let mut dst = 0;
        c = 0;
        while c < self.arena.len() {
            let n = HDR + self.arena[c] as usize;
            if let Some(b) = self.bucket(c) {
                if b > limit || (b == limit && target != 0) {
                    if b == limit { target -= 1; }
                    self.arena[c + 1] |= 1;
                    self.deleted += 1;
                }
            }
            if self.arena[c + 1] & 1 == 0 { self.arena[c + 2] = dst as i32; dst += n; }
            c += n;
        }
        for ws in &mut self.watches {
            ws.retain_mut(|(c, _)| {
                if self.arena[*c + 1] & 1 != 0 { false }
                else { *c = self.arena[*c + 2] as usize; true }
            });
        }
        for &l in &self.trail {
            let r = &mut self.reason[l / 2];
            if *r >= 0 { *r = self.arena[*r as usize + 2]; }
        }
        c = 0;
        while c < self.arena.len() {
            let n = HDR + self.arena[c] as usize;
            if self.arena[c + 1] & 1 == 0 {
                let d = self.arena[c + 2] as usize;
                self.arena.copy_within(c..c + n, d);
            }
            c += n;
        }
        self.arena.truncate(dst);
        self.reductions += 1;
    }

    fn solve(&mut self, flat: &[i32]) -> bool {
        if self.install(flat) { return false; }
        let (mut local, mut limit) = (0, 100);
        let (mut reduce_at, mut gap) = (2000, 2000);
        loop {
            let cf = self.propagate();
            if cf != NONE {
                self.conflicts += 1;
                local += 1;
                if self.limits.is_empty() { return false; }
                let (bt, lbd) = self.analyze(cf);
                self.retract(bt);
                self.learn(lbd);
                continue;
            }
            if local >= limit {
                self.retract(0);
                self.restarts += 1;
                limit = 100 * luby(self.restarts);
                local = 0;
                continue;
            }
            if self.conflicts >= reduce_at {
                self.reduce();
                gap += 300;
                reduce_at = self.conflicts + gap;
            }
            loop {
                let Some(v) = self.pop() else { return true; };
                if self.val[2 * v] == 0 {
                    self.limits.push(self.trail.len());
                    self.decisions += 1;
                    self.enqueue(2 * v + self.phase[v], NONE);
                    break;
                }
            }
        }
    }
}

fn luby(mut x: usize) -> usize {
    let (mut size, mut seq) = (1, 0);
    while size < x + 1 { size = 2 * size + 1; seq += 1; }
    while size - 1 != x { size = (size - 1) / 2; seq -= 1; x %= size; }
    1 << seq
}

fn main() {
    let start = Instant::now();
    let path = env::args_os().nth(1).expect("usage: cdcl FILE.cnf");
    let input = fs::read_to_string(path).expect("read DIMACS");
    let mut toks = input.lines().filter(|l| !l.trim_start().starts_with('c')).flat_map(str::split_ascii_whitespace);
    assert_eq!(toks.next(), Some("p"));
    assert_eq!(toks.next(), Some("cnf"));
    let n: usize = toks.next().unwrap().parse().unwrap();
    let rows: usize = toks.next().unwrap().parse().unwrap();
    let flat: Vec<i32> = toks.map(|s| s.parse().expect("signed DIMACS literal")).collect();
    assert_eq!(flat.iter().filter(|&&l| l == 0).count(), rows);
    assert!(flat.is_empty() || flat.last() == Some(&0));
    assert!(flat.iter().all(|l| l.unsigned_abs() as usize <= n));
    let loaded = Instant::now();
    let mut s = Solver::new(n);
    let sat = s.solve(&flat);
    let solve_ns = loaded.elapsed().as_nanos();
    println!("s {}", if sat { "SATISFIABLE" } else { "UNSATISFIABLE" });
    println!("c stats conflicts {} decisions {} propagations {} restarts {} reductions {} deleted {} parse_ns {} solve_ns {}",
             s.conflicts, s.decisions, s.props, s.restarts, s.reductions, s.deleted, (loaded - start).as_nanos(), solve_ns);
    if sat {
        print!("v");
        for v in 1..=n { print!(" {}", if s.val[2 * v] == 1 { v as i32 } else { -(v as i32) }); }
        println!(" 0");
    }
    process::exit(if sat { 10 } else { 20 });
}
