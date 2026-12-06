"""Regenerate the scalar tensor benchmark ports from baseline.py (no third-party imports).

The generated arms build without this tool. Run `python3 port.py --check` to
verify the emitted programs. NumPy implements the same panel operations in
baseline.py with its native flat arrays, BLAS and Householder/LU routines.
"""
import ast
from pathlib import Path
import sys

SCALAR = '''
def clone(a: Mat) -> Mat:
    b: Mat = zeros(a.rows, a.cols)
    for i in range(a.rows):
        for j in range(a.cols):
            put(b, i, j, get(a, i, j))
    return b

def transpose(a: Mat) -> Mat:
    b: Mat = zeros(a.cols, a.rows)
    i: int = 0
    while i < a.rows:
        ie: int = i + 32
        if ie > a.rows:
            ie = a.rows
        j: int = 0
        while j < a.cols:
            je: int = j + 32
            if je > a.cols:
                je = a.cols
            transpose_block(a, b, i, ie, j, je)
            j = je
        i = ie
    return b

def gemm(a: Mat, b: Mat) -> Mat:
    c: Mat = zeros(a.rows, b.cols)
    if a.cols < 16 and b.cols >= 16:
        for i in range(a.rows):
            for k in range(a.cols):
                axpy(c, i, b, k, get(a, i, k))
        return c
    bt: Mat = transpose(b)
    for i in range(a.rows):
        for j in range(b.cols):
            put(c, i, j, rowdot(a, i, bt, j))
    return c

def dot(a: Mat, b: Mat) -> float:
    return rowdot(reshape(a, 1, a.rows * a.cols), 0, reshape(b, 1, b.rows * b.cols), 0)

def residual(a: Mat, b: Mat) -> float:
    ss: float = 0.0
    for i in range(a.rows):
        for j in range(a.cols):
            v: float = get(a, i, j) - get(b, i, j)
            ss = ss + v * v
    return sqrt(ss)

def qr(a: Mat) -> Mats:
    count: int = a.rows
    if a.cols < count:
        count = a.cols
    w: Mat = transpose(a)
    h: Mat = zeros(count, a.rows)
    tau: Mat = zeros(1, count)
    for k in range(count):
        ss: float = 0.0
        for i in range(k + 1, a.rows):
            v: float = get(w, k, i)
            ss = ss + v * v
        if ss != 0.0:
            x: float = get(w, k, k)
            beta: float = sqrt(ss + x * x)
            if x >= 0.0:
                beta = -beta
            tk: float = (beta - x) / beta
            put(tau, 0, k, tk)
            for i in range(k + 1, a.rows):
                put(h, k, i, get(w, k, i) / (x - beta))
            reflect(w, h, k, k + 1, tk)
            put(w, k, k, beta)
    r: Mat = zeros(count, a.cols)
    q: Mat = zeros(count, a.rows)
    for i in range(count):
        put(q, i, i, 1.0)
        for j in range(i, a.cols):
            put(r, i, j, get(w, j, i))
    for i in reversed(range(count)):
        reflect(q, h, i, i, get(tau, 0, i))
    out: Mats = new_mats(2)
    out[0] = transpose(q)
    out[1] = r
    return out

def swap_rows(a: Mat, x: int, y: int) -> None:
    for j in range(a.cols):
        v: float = get(a, x, j)
        put(a, x, j, get(a, y, j))
        put(a, y, j, v)

def solve(a: Mat, b: Mat) -> Mat:
    lu: Mat = clone(a)
    x: Mat = clone(b)
    for i in range(a.rows):
        p: int = i
        for j in range(i + 1, a.rows):
            if abs(get(lu, j, i)) > abs(get(lu, p, i)):
                p = j
        if p != i:
            swap_rows(lu, p, i)
            swap_rows(x, p, i)
        for j in range(i + 1, a.rows):
            v: float = get(lu, j, i) / get(lu, i, i)
            for k in range(i + 1, a.rows):
                put(lu, j, k, get(lu, j, k) - v * get(lu, i, k))
            for k in range(x.cols):
                put(x, j, k, get(x, j, k) - v * get(x, i, k))
    for i in reversed(range(a.rows)):
        for k in range(x.cols):
            acc: float = get(x, i, k)
            for j in range(i + 1, a.rows):
                acc = acc - get(lu, i, j) * get(x, j, k)
            put(x, i, k, acc / get(lu, i, i))
    return x

def reorder(a: Mat, ds: Ints, mode: int, folding: bool) -> Mat:
    n: int = a.rows * a.cols
    width: int = ds[mode]
    cols: int = n // width
    block: int = 1
    for i in range(mode + 1, 3):
        block = block * ds[i]
    if cols == block or width == 1:
        if folding:
            return reshape(a, 1, n)
        return reshape(a, width, cols)
    if block == 1:
        if folding:
            return reshape(transpose(reshape(a, width, cols)), 1, n)
        return transpose(reshape(a, cols, width))
    out: Mat = zeros(1, n)
    for row in range(width):
        off: int = 0
        while off < cols:
            dense: int = off * width + row * block
            panel: int = row * cols + off
            if folding:
                copy_span(out, dense, a, panel, block)
            else:
                copy_span(out, panel, a, dense, block)
            off = off + block
    if folding:
        return out
    return reshape(out, width, cols)

def unfold(a: Mat, ds: Ints, mode: int) -> Mat:
    return reorder(a, ds, mode, False)

def fold(a: Mat, ds: Ints, mode: int) -> Mat:
    return reorder(a, ds, mode, True)

def kr(a: Mat, b: Mat) -> Mat:
    z: Mat = zeros(a.rows * b.rows, a.cols)
    for i in range(a.rows):
        for j in range(b.rows):
            for k in range(a.cols):
                put(z, i * b.rows + j, k, get(a, i, k) * get(b, j, k))
    return z

def hadamard(a: Mat, b: Mat) -> None:
    for i in range(a.rows):
        for j in range(a.cols):
            put(a, i, j, get(a, i, j) * get(b, i, j))

def column_scale(a: Mat, j: int, scale: float) -> None:
    for i in range(a.rows):
        put(a, i, j, get(a, i, j) * scale)
'''

PREFACE = {
    'c': '''#define _POSIX_C_SOURCE 200809L
#include <stdbool.h>
#include <stddef.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { size_t rows, cols; double *a; } Mat;
typedef Mat *Mats;
typedef size_t *Ints;
typedef struct Block { struct Block *next; size_t bytes; max_align_t alignment; } Block;
static Block *top;
static size_t live;
static void *allocate(size_t size) {
    const size_t max_bytes = 256 * 1024 * 1024;
    if (live > max_bytes - sizeof(Block) || size > max_bytes - live - sizeof(Block)) abort();
    Block *p = calloc(1, sizeof(Block) + size);
    if (!p) abort();
    p->bytes = sizeof(Block) + size;
    live += p->bytes;
    p->next = top;
    top = p;
    return p + 1;
}
static void release_until(Block *keep) {
    while (top != keep) {
        Block *p = top;
        top = p->next;
        live -= p->bytes;
        free(p);
    }
}
static Mat reshape(Mat a, size_t r, size_t c) { return (Mat){r, c, a.a}; }
static Mat zeros(size_t r, size_t c) { return (Mat){r, c, allocate(r*c*sizeof(double))}; }
static Mats new_mats(size_t n) { return allocate(n*sizeof(Mat)); }
static Ints new_ints(size_t n) { return allocate(n*sizeof(size_t)); }
static double get(Mat a, size_t i, size_t j) { return a.a[i*a.cols+j]; }
static void put(Mat a, size_t i, size_t j, double v) { a.a[i*a.cols+j] = v; }
static double i2f(size_t x) { return (double)x; }
''',
    'rs': '''#![allow(unused_mut, unused_variables, unused_parens)]
use std::time::Instant;

#[derive(Clone, Copy, Default)]
struct Mat { rows: usize, cols: usize, off: usize }
type Mats = Vec<Mat>;
type Ints = Vec<usize>;

#[derive(Default)]
struct Work { data: Vec<f64> }
impl Work {
    fn reshape(&self, a: Mat, rows: usize, cols: usize) -> Mat { Mat { rows, cols, off: a.off } }
    fn zeros(&mut self, rows: usize, cols: usize) -> Mat {
        let off = self.data.len();
        self.data.resize(off + rows*cols, 0.0);
        Mat { rows, cols, off }
    }
    fn new_mats(&self, n: usize) -> Mats { vec![Mat::default(); n] }
    fn new_ints(&self, n: usize) -> Ints { vec![0; n] }
    #[inline] fn get(&self, a: Mat, i: usize, j: usize) -> f64 { self.data[a.off+i*a.cols+j] }
    #[inline] fn put(&mut self, a: Mat, i: usize, j: usize, v: f64) { self.data[a.off+i*a.cols+j] = v; }
    fn i2f(&self, x: usize) -> f64 { x as f64 }
''',
    'go': '''package main

import (
    "fmt"
    "math"
    "os"
    "strconv"
    "time"
)

type Mat struct { rows, cols int; a []float64 }
type Mats = []Mat
type Ints = []int
func reshape(a Mat, rows, cols int) Mat { return Mat{rows, cols, a.a} }
func zeros(rows, cols int) Mat { return Mat{rows, cols, make([]float64, rows*cols)} }
func new_mats(n int) Mats { return make(Mats, n) }
func new_ints(n int) Ints { return make(Ints, n) }
func get(a Mat, i, j int) float64 { return a.a[i*a.cols+j] }
func put(a Mat, i, j int, v float64) { a.a[i*a.cols+j] = v }
func i2f(x int) float64 { return float64(x) }
''',
    'js': ''''use strict';
const reshape = (a, rows, cols) => ({rows, cols, a: a.a});
const zeros = (rows, cols) => ({rows, cols, a: new Float64Array(rows * cols)});
const new_mats = n => new Array(n);
const new_ints = n => new Int32Array(n);
const get = (a, i, j) => a.a[i*a.cols+j];
const put = (a, i, j, v) => { a.a[i*a.cols+j] = v; };
const i2f = x => x;
''',
}

PANELS = {
    'c': r'''static void copy_span(Mat dst, size_t di, Mat src, size_t si, size_t n) {
    memcpy(dst.a + di, src.a + si, n * sizeof(double));
}
static void transpose_block(Mat src, Mat dst, size_t i0, size_t i1, size_t j0, size_t j1) {
    const double *restrict a = src.a;
    double *restrict b = dst.a;
    for (size_t i = i0; i < i1; ++i)
        for (size_t j = j0; j < j1; ++j) b[j*dst.cols+i] = a[i*src.cols+j];
}
static double rowdot(Mat a, size_t i, Mat b, size_t j) {
    const double *x = a.a+i*a.cols, *y = b.a+j*b.cols;
    double s0=0, s1=0, s2=0, s3=0;
    size_t k=0;
    for (; k+4 <= a.cols; k+=4) {
        s0 += x[k]*y[k]; s1 += x[k+1]*y[k+1];
        s2 += x[k+2]*y[k+2]; s3 += x[k+3]*y[k+3];
    }
    s0 = (s0+s1)+(s2+s3);
    for (; k < a.cols; ++k) s0 += x[k]*y[k];
    return s0;
}
static void axpy(Mat a, size_t i, Mat b, size_t j, double alpha) {
    double *restrict dst = a.a+i*a.cols;
    const double *restrict src = b.a+j*b.cols;
    for (size_t k=0; k<a.cols; ++k) dst[k] += alpha*src[k];
}
static void rotate(Mat a, size_t p, size_t q, double c, double s) {
    double *restrict x = a.a+p*a.cols, *restrict y = a.a+q*a.cols;
    for (size_t k=0; k<a.cols; ++k) {
        double u=x[k], v=y[k]; x[k]=c*u-s*v; y[k]=s*u+c*v;
    }
}
static void reflect(Mat w, Mat h, size_t k, size_t start, double tau) {
    const double *restrict v=h.a+k*h.cols;
    for (size_t j=start; j<w.rows; ++j) {
        double *restrict x=w.a+j*w.cols;
        double s=x[k];
        for (size_t i=k+1; i<w.cols; ++i) s += v[i]*x[i];
        double alpha=s*tau;
        x[k] -= alpha;
        for (size_t i=k+1; i<w.cols; ++i) x[i] -= alpha*v[i];
    }
}
''',
    'rs': r'''    // Both ranges are allocated in the same flat arena, but never overlap.
    #[inline]
    fn disjoint(&mut self, x: usize, xn: usize, y: usize, yn: usize) -> (&mut [f64], &mut [f64]) {
        if x < y {
            let (lo, hi) = self.data.split_at_mut(y);
            (&mut lo[x..x+xn], &mut hi[..yn])
        } else {
            let (lo, hi) = self.data.split_at_mut(x);
            (&mut hi[..xn], &mut lo[y..y+yn])
        }
    }
    #[inline]
    fn row(&self, m: Mat, i: usize) -> &[f64] {
        let start = m.off+i*m.cols;
        &self.data[start..start+m.cols]
    }
    fn copy_span(&mut self, dst: Mat, di: usize, src: Mat, si: usize, n: usize) {
        let (d, s) = self.disjoint(dst.off+di, n, src.off+si, n);
        d.copy_from_slice(s);
    }
    fn transpose_block(&mut self, src: Mat, dst: Mat, i0: usize, i1: usize, j0: usize, j1: usize) {
        let (a,b) = self.disjoint(src.off, src.rows*src.cols, dst.off, dst.rows*dst.cols);
        for (i, row) in a.chunks_exact(src.cols).enumerate().take(i1).skip(i0) {
            for (col, value) in b.chunks_exact_mut(dst.cols).zip(row.iter()).take(j1).skip(j0) {
                col[i] = *value;
            }
        }
    }
    #[inline]
    fn rowdot(&self, a: Mat, i: usize, b: Mat, j: usize) -> f64 {
        let (x,y) = (self.row(a,i), self.row(b,j));
        let mut s = [0.0; 4];
        let (mut xs, mut ys) = (x.chunks_exact(4), y.chunks_exact(4));
        for (u,v) in xs.by_ref().zip(ys.by_ref()) {
            for k in 0..4 { s[k] = u[k].mul_add(v[k],s[k]); }
        }
        let mut sum = (s[0]+s[1])+(s[2]+s[3]);
        for (&u,&v) in xs.remainder().iter().zip(ys.remainder()) { sum = u.mul_add(v,sum); }
        sum
    }
    #[inline]
    fn axpy(&mut self, a: Mat, i: usize, b: Mat, j: usize, alpha: f64) {
        let (x,y) = self.disjoint(a.off+i*a.cols, a.cols, b.off+j*b.cols, b.cols);
        for (u,&v) in x.iter_mut().zip(y.iter()) { *u = alpha.mul_add(v,*u); }
    }
    fn rotate(&mut self, a: Mat, p: usize, q: usize, c: f64, s: f64) {
        let (x,y) = self.disjoint(a.off+p*a.cols, a.cols, a.off+q*a.cols, a.cols);
        for (u,v) in x.iter_mut().zip(y.iter_mut()) {
            let (up,vp) = (*u,*v); *u = (-s).mul_add(vp,c*up); *v = s.mul_add(up,c*vp);
        }
    }
    fn reflect(&mut self, w: Mat, h: Mat, k: usize, start: usize, tau: f64) {
        let (rows,v) = self.disjoint(w.off,w.rows*w.cols,h.off+k*h.cols,h.cols);
        for row in rows.chunks_exact_mut(w.cols).skip(start) {
            let mut s=row[k];
            for (&x,&u) in row[k+1..].iter().zip(&v[k+1..]) { s = u.mul_add(x,s); }
            let alpha = s*tau;
            row[k] -= alpha;
            for (x,&u) in row[k+1..].iter_mut().zip(&v[k+1..]) { *x = (-alpha).mul_add(u,*x); }
        }
    }
''',
    'go': r'''func row(m Mat, i int) []float64 { return m.a[i*m.cols:(i+1)*m.cols] }
func copy_span(dst Mat, di int, src Mat, si, n int) {
    copy(dst.a[di:di+n],src.a[si:si+n])
}
func transpose_block(src, dst Mat, i0, i1, j0, j1 int) {
    for i:=i0; i<i1; i++ {
        x:=row(src,i)
        for j:=j0; j<j1; j++ { dst.a[j*dst.cols+i]=x[j] }
    }
}
func rowdot(a Mat, i int, b Mat, j int) float64 {
    x,y:=row(a,i),row(b,j)
    _=y[len(x)-1]
    s0,s1,s2,s3:=0.0,0.0,0.0,0.0
    k:=0
    for ; k+4<=len(x); k+=4 {
        s0+=x[k]*y[k]; s1+=x[k+1]*y[k+1]
        s2+=x[k+2]*y[k+2]; s3+=x[k+3]*y[k+3]
    }
    s0=(s0+s1)+(s2+s3)
    for ; k<len(x); k++ { s0+=x[k]*y[k] }
    return s0
}
func axpy(a Mat, i int, b Mat, j int, alpha float64) {
    x,y:=row(a,i),row(b,j)
    _=y[len(x)-1]
    for k:=range x { x[k]+=alpha*y[k] }
}
func rotate(a Mat,p,q int,c,s float64) {
    x,y:=row(a,p),row(a,q)
    _=y[len(x)-1]
    for k,u:=range x { v:=y[k]; x[k]=c*u-s*v; y[k]=s*u+c*v }
}
func reflect(w,h Mat,k,start int,tau float64) {
    v:=row(h,k)[k+1:]
    for j:=start;j<w.rows;j++ {
        x:=row(w,j)
        s:=x[k]
        tail:=x[k+1:]
        for i,u:=range v { s+=u*tail[i] }
        alpha:=s*tau
        x[k]-=alpha
        for i,u:=range v { tail[i]-=alpha*u }
    }
}
''',
    'js': r'''function copy_span(dst,di,src,si,n) { dst.a.set(src.a.subarray(si,si+n),di); }
function transpose_block(src,dst,i0,i1,j0,j1) {
    for (let i=i0; i<i1; ++i)
        for (let j=j0; j<j1; ++j) dst.a[j*dst.cols+i]=src.a[i*src.cols+j];
}
function rowdot(a,i,b,j) {
    const ni=i*a.cols, nj=j*b.cols, x=a.a, y=b.a;
    let s0=0,s1=0,s2=0,s3=0,k=0;
    for (; k+4<=a.cols; k+=4) {
        s0+=x[ni+k]*y[nj+k]; s1+=x[ni+k+1]*y[nj+k+1];
        s2+=x[ni+k+2]*y[nj+k+2]; s3+=x[ni+k+3]*y[nj+k+3];
    }
    s0=(s0+s1)+(s2+s3);
    for (; k<a.cols; ++k) s0+=x[ni+k]*y[nj+k];
    return s0;
}
function axpy(a,i,b,j,alpha) {
    const ni=i*a.cols, nj=j*b.cols, x=a.a, y=b.a;
    for (let k=0;k<a.cols;++k) x[ni+k]+=alpha*y[nj+k];
}
function rotate(a,p,q,c,s) {
    const n=p*a.cols, m=q*a.cols, x=a.a;
    for (let k=0;k<a.cols;++k) {
        const u=x[n+k],v=x[m+k]; x[n+k]=c*u-s*v; x[m+k]=s*u+c*v;
    }
}
function reflect(w,h,k,start,tau) {
    const off=k*h.cols, x=w.a, v=h.a;
    for (let j=start;j<w.rows;++j) {
        const r=j*w.cols;
        let s=x[r+k];
        for (let i=k+1;i<w.cols;++i) s+=v[off+i]*x[r+i];
        const alpha=s*tau;
        x[r+k]-=alpha;
        for (let i=k+1;i<w.cols;++i) x[r+i]-=alpha*v[off+i];
    }
}
''',
}

MAIN = {
    'c': '''
static double clock_ms(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts)) abort();
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec * 1e-6;
}
static long long quant(double v) { return (long long)(v*1e6+(v<0.0?-0.5:0.5)); }
int main(int argc, char **argv) {
    if (argc != 4) return 2;
    size_t reps = (size_t)strtoul(argv[2], NULL, 10), warm = (size_t)strtoul(argv[3], NULL, 10);
    if (reps == 0) return 2;
    Mat (*work)(Mat), a;
    if (!strcmp(argv[1], "tucker")) { work = tucker; a = entries(1, 110592, 12345, false); }
    else if (!strcmp(argv[1], "cp")) { work = cp; a = entries(1, 64000, 12345, false); }
    else if (!strcmp(argv[1], "tt")) { work = tt_pipe; a = tt_fixture(); }
    else return 2;
    Block *keep = top;
    for (size_t j = 0; j < warm; ++j) { (void)work(a); release_until(keep); }
    double start = clock_ms();
    Mat out = {0};
    for (size_t j = 0; j < reps; ++j) { release_until(keep); out = work(a); }
    double ms = (clock_ms() - start) / (double)reps;
    printf("WORKLOAD %s MS %.6f CHECKSUM %lld", argv[1], ms, quant(sqrt(dot(out, out))));
    for (size_t j = 0; j <= 16; ++j) printf(":%lld", quant(out.a[j*(out.rows*out.cols-1)/16]));
    puts("");
    release_until(NULL);
    return 0;
}
''',
    'rs': '''
}
fn quant(v: f64) -> i64 { (v * 1e6 + if v < 0.0 { -0.5 } else { 0.5 }) as i64 }
fn main() {
    let args: Vec<String> = std::env::args().collect();
    let (reps, warm) = (args[2].parse::<usize>().unwrap(), args[3].parse::<usize>().unwrap());
    assert!(reps > 0);
    let mut arena = Work::default();
    let (work, a): (fn(&mut Work, Mat) -> Mat, Mat) = match args[1].as_str() {
        "tucker" => (Work::tucker, arena.entries(1, 110592, 12345, false)),
        "cp" => (Work::cp, arena.entries(1, 64000, 12345, false)),
        "tt" => (Work::tt_pipe, arena.tt_fixture()),
        _ => panic!("unknown workload"),
    };
    let keep = arena.data.len();
    for _ in 0..warm { work(&mut arena, a); arena.data.truncate(keep); }
    let start = Instant::now();
    let mut y = Mat::default();
    for _ in 0..reps { arena.data.truncate(keep); y = work(&mut arena, a); }
    let ms = start.elapsed().as_secs_f64() * 1000.0 / reps as f64;
    print!("WORKLOAD {} MS {:.6} CHECKSUM {}", args[1], ms, quant(arena.dot(y, y).sqrt()));
    for i in 0..17 { print!(":{}", quant(arena.data[y.off+i*(y.rows*y.cols-1)/16])); }
    println!();
}
''',
    'go': '''
func quant(v float64) int64 {
    if v < 0.0 { return int64(v*1e6-0.5) }
    return int64(v*1e6+0.5)
}
func main() {
    name := os.Args[1]
    reps, err := strconv.Atoi(os.Args[2]); if err != nil || reps < 1 { panic("invalid reps") }
    warm, err := strconv.Atoi(os.Args[3]); if err != nil || warm < 0 { panic("invalid warmup") }
    var a Mat
    var work func(Mat) Mat
    switch name {
    case "tucker": work, a = tucker, entries(1,110592,12345,false)
    case "cp": work, a = cp, entries(1,64000,12345,false)
    case "tt": work, a = tt_pipe, tt_fixture()
    default: panic("unknown workload")
    }
    for i := 0; i < warm; i++ { work(a) }
    start := time.Now()
    var y Mat
    for i := 0; i < reps; i++ { y = work(a) }
    ms := float64(time.Since(start).Nanoseconds()) / (1e6 * float64(reps))
    fmt.Printf("WORKLOAD %s MS %.6f CHECKSUM %d", name, ms, quant(math.Sqrt(dot(y,y))))
    for i:=0; i<17; i++ { fmt.Printf(":%d", quant(y.a[i*(len(y.a)-1)/16])) }
    fmt.Println()
}
''',
    'js': '''
const [name, rs, ws] = process.argv.slice(2);
const reps = Number(rs), warm = Number(ws);
if (!Number.isSafeInteger(reps) || reps < 1 || !Number.isSafeInteger(warm) || warm < 0) throw Error('invalid repetitions');
let a, work;
if (name === 'tucker') { work = tucker; a = entries(1,110592,12345,false); }
else if (name === 'cp') { work = cp; a = entries(1,64000,12345,false); }
else if (name === 'tt') { work = tt_pipe; a = tt_fixture(); }
else { throw Error('unknown workload'); }
for (let i = 0; i < warm; i++) work(a);
const start = process.hrtime.bigint();
let y;
for (let i = 0; i < reps; i++) y = work(a);
const ms = Number(process.hrtime.bigint() - start) / (1e6*reps);
const quant = v => Math.trunc(v*1e6 + (v<0?-0.5:0.5));
const sum = [quant(Math.sqrt(dot(y,y)))];
for (let i = 0; i < 17; i++) sum.push(quant(y.a[Math.trunc(i*(y.a.length-1)/16)]));
console.log(`WORKLOAD ${name} MS ${ms.toFixed(6)} CHECKSUM ${sum.join(':')}`);
''',
}

TYPES = {
    'c': {'int': 'size_t', 'float': 'double', 'None': 'void'},
    'rs': {'int': 'usize', 'float': 'f64', 'None': '()'},
    'go': {'float': 'float64', 'None': ''},
    'js': {},
}
OPS = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.FloorDiv: '/', ast.Mod: '%',
       ast.Eq: '==', ast.NotEq: '!=', ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>='}


class Port:
    def __init__(self, lang):
        self.lang = lang
        self.lines = []
        self.temp = 0
        self.depth = 1 if lang == 'rs' else 0

    def line(self, text):
        self.lines.append('    ' * self.depth + text)

    def typ(self, x):
        key = x.id if isinstance(x, ast.Name) else str(x.value)
        return TYPES[self.lang].get(key, key)

    def expr(self, e):
        target = self.lang
        f = self.expr
        if isinstance(e, ast.Name):
            return e.id
        if isinstance(e, ast.Constant):
            return str(e.value).lower() if isinstance(e.value, bool) else repr(e.value)
        if isinstance(e, ast.Attribute):
            return f'{f(e.value)}.{e.attr}'
        if isinstance(e, ast.Subscript):
            return f'{f(e.value)}[{f(e.slice)}]'
        if isinstance(e, ast.BinOp):
            s = f'{f(e.left)} {OPS[type(e.op)]} {f(e.right)}'
            return f'Math.trunc({s})' if target == 'js' and isinstance(e.op, ast.FloorDiv) else f'({s})'
        if isinstance(e, ast.BoolOp):
            op = ' && ' if isinstance(e.op, ast.And) else ' || '
            return '(' + op.join(map(f, e.values)) + ')'
        if isinstance(e, ast.Compare) and len(e.ops) == 1:
            return f'{f(e.left)} {OPS[type(e.ops[0])]} {f(e.comparators[0])}'
        if isinstance(e, ast.UnaryOp):
            return ('!' if isinstance(e.op, ast.Not) else '-') + f'({f(e.operand)})'
        if isinstance(e, ast.Call) and isinstance(e.func, ast.Name):
            n = e.func.id
            if n in ('sqrt', 'hypot', 'abs'):
                if target == 'rs':
                    args = ', '.join(f(x) for x in e.args)
                    return f'f64::{n}({args})'
                n = {'c': {'abs': 'fabs'}, 'go': {'abs': 'math.Abs', 'sqrt': 'math.Sqrt', 'hypot': 'math.Hypot'},
                     'js': {'abs': 'Math.abs', 'sqrt': 'Math.sqrt', 'hypot': 'Math.hypot'}}[target].get(n, n)
            elif target == 'rs':
                n = 'self.' + n
                # CP overwrites factor slots in place, whereas sums/QR may consume their lists.
                for i, x in enumerate(e.args):
                    if (e.func.id, i) == ('cp_update', 1):
                        e.args[i] = ast.Name(id='&mut ' + f(x))
                    if (e.func.id, i) in {('mode_prod', 1), ('reorder', 1), ('unfold', 1), ('fold', 1),
                                          ('cp_update', 2), ('cp_predict', 0), ('tt_sum', 0), ('tt_sum', 1),
                                          ('tt_dot', 0), ('tt_dot', 1), ('contract', 1), ('contract', 2)}:
                        xname = f(x)
                        if xname not in ('dims', 'ds') or e.func.id == 'mode_prod':
                            prefix = '&mut ' if e.func.id == 'mode_prod' else '&'
                            e.args[i] = ast.Name(id=prefix + xname)
            args = []
            for x in e.args:
                value = f(x)
                if target == 'rs' and any(isinstance(call, ast.Call) and call.func.id not in
                                          ('get', 'reshape', 'i2f', 'rowdot', 'sqrt', 'abs', 'hypot')
                                          for call in ast.walk(x)):
                    # Evaluate nested mutable borrows before calling the outer method.
                    self.temp += 1
                    tmp = f'arg_{self.temp}'
                    self.line(f'let {tmp} = {value};')
                    value = tmp
                args.append(value)
            return f'{n}({", ".join(args)})'
        raise TypeError(ast.dump(e))

    def body(self, body):
        self.depth += 1
        for s in body:
            self.stmt(s)
        self.depth -= 1

    def stmt(self, s):
        f = self.expr
        lang = self.lang
        end = '' if lang == 'go' else ';'
        if isinstance(s, ast.AnnAssign):
            name, value = f(s.target), f(s.value)
            decl = {'go': f'{name} :=', 'js': f'let {name} =', 'rs': f'let mut {name}: {self.typ(s.annotation)} =',
                    'c': f'{self.typ(s.annotation)} {name} ='}[lang]
            self.line(f'{decl} {value}{end}')
        elif isinstance(s, ast.Assign):
            self.line(f'{f(s.targets[0])} = {f(s.value)}{end}')
        elif isinstance(s, ast.Return):
            self.line(f'return {f(s.value)}{end}')
        elif isinstance(s, ast.Expr):
            self.line(f'{f(s.value)}{end}')
        elif isinstance(s, ast.Break):
            self.line(f'break{end}')
        elif isinstance(s, (ast.If, ast.While)):
            test = f(s.test)
            keyword = 'if' if isinstance(s, ast.If) else 'while'
            if lang == 'go' and keyword == 'while':
                keyword = 'for'
            if lang in ('c', 'js'):
                test = f'({test})'
            self.line(f'{keyword} {test} {{')
            self.body(s.body)
            if s.orelse:
                self.line('} else {')
                self.body(s.orelse)
            self.line('}')
        elif isinstance(s, ast.For):
            name = f(s.target)
            rev = s.iter.func.id == 'reversed'
            loop = s.iter.args[0] if rev else s.iter
            lo, hi = ('0', f(loop.args[0])) if len(loop.args) == 1 else tuple(map(f, loop.args))
            x = f'{name}_rev' if rev else name
            if lang == 'rs':
                bounds = f'({lo}..{hi}).rev()' if rev else f'{lo}..{hi}'
                self.line(f'for {name} in {bounds} {{')
            else:
                first, test, step = (hi, f'{x} > 0', f'--{x}') if rev else (lo, f'{x} < {hi}', f'++{x}')
                if lang == 'go':
                    self.line(f'for {x} := {first}; {test}; {x}{"--" if rev else "++"} {{')
                else:
                    self.line(f'for ({"size_t" if lang == "c" else "let"} {x} = {first}; {test}; {step}) {{')
                if rev:
                    self.depth += 1
                    decl = {'go': f'{name} :=', 'js': f'let {name} =', 'c': f'size_t {name} ='}[lang]
                    self.line(f'{decl} {x} - 1{end}')
                    self.depth -= 1
            if lang == 'go' and not any(isinstance(e, ast.Name) and e.id == name for child in s.body for e in ast.walk(child)):
                self.depth += 1
                self.line(f'_ = {name}')
                self.depth -= 1
            self.body(s.body)
            self.line('}')
        else:
            raise TypeError(ast.dump(s))

    def function(self, s):
        lang = self.lang
        args = [(x.arg, self.typ(x.annotation)) for x in s.args.args]
        out = self.typ(s.returns)
        if lang == 'rs':
            borrowed = {'reorder': {'ds'}, 'unfold': {'ds'}, 'fold': {'ds'}, 'cp_predict': {'fac'},
                        'cp_update': {'dim'}, 'tt_sum': {'a', 'b'}, 'tt_dot': {'a', 'b'}, 'contract': {'dims0', 'factors'}}
            mutable = {'mode_prod': {'dims'}, 'cp_update': {'fac'}}
            args = [(n, '&mut ' + t if n in mutable.get(s.name, ()) else '&' + t if n in borrowed.get(s.name, ()) else t)
                    for n, t in args]
            defined = ', '.join(f'{"mut " if n in ("x", "state") and not t.startswith("&") else ""}{n}: {t}' for n, t in args)
            header = f'fn {s.name}(&mut self{", " if defined else ""}{defined}) -> {out}'
        elif lang == 'c':
            header = f'static {out} {s.name}({", ".join(f"{t} {n}" for n, t in args) or "void"})'
        elif lang == 'go':
            header = f'func {s.name}({", ".join(f"{n} {t}" for n, t in args)}) {out}'.rstrip()
        else:
            header = f'function {s.name}({", ".join(n for n, _ in args)})'
        self.line(header + ' {')
        self.body(s.body)
        self.line('}')
        self.lines.append('')


def main():
    root = Path(__file__).resolve().parent
    src = (root / 'baseline.py').read_text().split('# BEGIN SHARED WORKLOADS')[1].split('# END SHARED WORKLOADS')[0]
    for lang in TYPES:
        port = Port(lang)
        nodes = ast.parse(SCALAR + '\n' + src[src.index('\ndef '):]).body
        for f in nodes:
            port.function(f)
        comment = '// Generated by port.py from baseline.py and the scalar panel primitives. Do not edit.\n'
        data = comment + PREFACE[lang] + '\n' + PANELS[lang] + '\n' + '\n'.join(port.lines) + MAIN[lang]
        path = root / f'baseline.{lang}'
        if '--check' in sys.argv:
            if not path.exists() or path.read_text() != data:
                raise SystemExit(f'{path.name} is stale; rerun port.py')
        else:
            path.write_text(data)


if __name__ == '__main__':
    main()
