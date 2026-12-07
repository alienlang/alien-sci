"""Emit native benchmark arms from reference.py or run the Python/NumPy arm.

The emitter translates a restricted, statically annotated subset: scalar arithmetic, fixed
scratch arrays, calls, branches and loops. Source, output, and runtime wrappers are separate
so changes to a benchmark algorithm need only be made in one place.
"""
import ast
from pathlib import Path
import struct
import sys
from time import perf_counter_ns

import numpy as np

import reference as ref


HERE = Path(__file__).parent
LENGTHS = (140000, 48, 64, 36, 11)
OUTPUTS = (20000, 3005, 3000)


def fixture(path):
    # Native-width LCG, with its low word defined independently of signed host arithmetic.
    seed = 987654321

    def draw():
        nonlocal seed
        seed = (1664525 * seed + 1013904223) & 0xFFFFFFFF
        return (seed + 0.5) / 4294967296.0

    values = []
    for _ in range(20000):
        values.extend((4 * draw() - 2, 4 * draw() - 2, 6 * draw() - 3,
                       8 * draw() - 4, 8 * draw() - 4, 6 * draw() - 3, 0.5 + 1.5 * draw()))
    values.extend((4.0, 0.0, 6.0, 7.0))
    # Small obstacle islands with variable gaps, not touching the start and goal.
    for x, y in ((0.05, 0.7), (1.5, 0.4), (2.5, 2.9), (2.0, 4.3), (1.0, 6.3), (2.5, 8.5),
                 (7.0, 0.6), (8.9, 0.7), (7.5, 3.9), (8.9, 5.9), (7.5, 8.4)):
        values.extend((x, y, x + 0.375, y + 0.4375))
    # Exact integral of the degree-seven boundary Hermite basis's fourth derivatives.
    values.extend((100800, 50400, 10080, 840, -100800, 50400, -10080, 840,
                   50400, 25920, 5400, 480, -50400, 24480, -4680, 360,
                   10080, 5400, 1200, 120, -10080, 4680, -840, 60,
                   840, 480, 120, 16, -840, 360, -60, 4,
                   -100800, -50400, -10080, -840, 100800, -50400, 10080, -840,
                   50400, 24480, 4680, 360, -50400, 25920, -5400, 480,
                   -10080, -4680, -840, -60, 10080, -5400, 1200, -120,
                   840, 360, 60, 4, -840, 480, -120, 16))
    for i in range(12):
        values.extend((i * 0.4, ((i * 7) % 13 - 6) * 0.125, ((i * i) % 11) * 0.25))
    values.extend(1.0 + (i * 11 % 5) * 0.125 for i in range(11))
    assert len(values) == sum(LENGTHS)
    path.write_bytes(struct.pack(f"<{len(values)}d", *values))


def checksum(x):
    v = np.array(x, dtype=np.float64)
    assert np.all(np.isfinite(v)) and np.all(np.abs(v) < 10000)
    q = np.copysign(np.floor(np.abs(v) * 16384.0 + 0.5), v).astype(np.int64)
    h = 2166136261
    for i in q.tolist():
        h = ((h ^ (i & 0xFFFFFFFF)) * 16777619) & 0xFFFFFFFF
    return h


def python_arm(path):
    x = np.fromfile(path, dtype="<f8", count=sum(LENGTHS) + 1)
    assert len(x) == sum(LENGTHS)
    a, o, h, p, t = (v.tolist() for v in np.split(x, np.cumsum(LENGTHS[:-1])))
    b, r, j = ([0.0] * n for n in OUTPUTS)
    s0 = perf_counter_ns()
    ref.rs_batch(a, b)
    s1 = perf_counter_ns()
    ref.rrt(o, r)
    s2 = perf_counter_ns()
    ref.trajectory(h, p, t, j)
    s3 = perf_counter_ns()
    assert r[0] >= 2.0
    print(s1 - s0, s2 - s1, s3 - s2, checksum(b), checksum(r), checksum(j))


class Native:
    types = {
        "c": {"float": "double", "int": "int32_t", "U32": "uint32_t", "Fv": "double *", "Iv": "int32_t *", "None": "void"},
        "rs": {"float": "f64", "int": "i32", "U32": "u32", "Fv": "&mut [f64]", "Iv": "&mut [i32]", "None": "()"},
        "go": {"float": "float64", "int": "int", "U32": "uint32", "Fv": "[]float64", "Iv": "[]int", "None": ""},
    }
    operators = {
        ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.FloorDiv: "/", ast.Mod: "%",
        ast.Lt: "<", ast.LtE: "<=", ast.Gt: ">", ast.GtE: ">=", ast.Eq: "==", ast.NotEq: "!=",
        ast.BitAnd: "&", ast.BitXor: "^", ast.LShift: "<<", ast.RShift: ">>",
        ast.USub: "-", ast.Not: "!", ast.And: "&&", ast.Or: "||",
    }

    def __init__(self, lang):
        self.lang = lang
        self.local_buffers = set()

    def typ(self, a):
        k = a.id if isinstance(a, ast.Name) else "None"
        return self.types[self.lang][k]

    def expr(self, n):
        E = self.expr
        match n:
            case ast.Name(id=i):
                return i
            case ast.Constant(value=v):
                return repr(v)
            case ast.BinOp(left=a, op=op, right=b):
                if self.lang == "js" and isinstance(op, ast.FloorDiv):
                    return f"(Math.trunc({E(a)} / {E(b)}))"
                return f"({E(a)} {self.operators[type(op)]} {E(b)})"
            case ast.UnaryOp(op=op, operand=a):
                return f"({self.operators[type(op)]}{E(a)})"
            case ast.BoolOp(op=op, values=xs):
                return "(" + f" {self.operators[type(op)]} ".join(map(E, xs)) + ")"
            case ast.Compare(left=a, ops=[op], comparators=[b]):
                return f"({E(a)} {self.operators[type(op)]} {E(b)})"
            case ast.Subscript(value=a, slice=i):
                index = f"({E(i)}) as usize" if self.lang == "rs" else E(i)
                return f"{E(a)}[{index}]"
            case ast.Call(func=ast.Name(id=f), args=args):
                xs = [f"&mut {a.id}" if self.lang == "rs" and isinstance(a, ast.Name) and a.id in self.local_buffers else E(a)
                      for a in args]
                if f == "float":
                    a = xs[0]
                    return {"c": f"((double) {a})", "rs": f"(({a}) as f64)", "go": f"float64({a})", "js": a}[self.lang]
                if f in ("min", "max") and self.lang == "rs":
                    # Numeric literals need a fixed receiver type when used as methods.
                    if isinstance(args[0], ast.Constant):
                        xs[0] += "f64" if isinstance(args[0].value, float) else "i32"
                    return f"({xs[0]}).{f}({xs[1]})"
                if f in ("sqrt", "sin", "cos", "log", "pow", "atan2", "abs") and self.lang == "rs":
                    method = {"pow": "powf", "log": "ln"}.get(f, f)
                    if isinstance(args[0], ast.Constant):
                        xs[0] += "f64"
                    return f"f64::{method}({', '.join(xs)})"
                if f in ("sqrt", "sin", "cos", "log", "pow", "atan2", "abs"):
                    if self.lang == "go":
                        f = "math." + f.capitalize()
                    elif self.lang == "js":
                        f = "Math." + f
                    elif f == "abs":
                        f = "fabs"
                if f in ("min", "max") and self.lang == "js":
                    f = "Math." + f
                return f"{f}({', '.join(xs)})"
            case _:
                raise ValueError(ast.dump(n))

    def body(self, seq, depth=1):
        return "\n".join(self.stmt(s, depth) for s in seq)

    def stmt(self, n, depth):
        w = "    " * depth
        E = self.expr
        semi = "" if self.lang == "go" else ";"
        match n:
            case ast.AnnAssign(target=ast.Name(id=v), annotation=t, value=ast.Call(func=ast.Name(id=f), args=[size])) if f in ("zeros", "izeros"):
                self.local_buffers.add(v)
                size = E(size)
                elem = "float" if f == "zeros" else "int"
                if self.lang == "js":
                    elem = "Float64Array" if f == "zeros" else "Int32Array"
                    return f"{w}const {v} = new {elem}({size});"
                T = self.types[self.lang][elem]
                if self.lang == "rs":
                    z = "0.0" if f == "zeros" else "0"
                    return f"{w}let mut {v}: Vec<{T}> = vec![{z}; {size}];"
                if self.lang == "go":
                    return f"{w}{v} := make([]{T}, {size})"
                return f"{w}{T} {v}[{size}] = {{0}};"
            case ast.AnnAssign(target=ast.Name(id=v), annotation=t, value=a):
                if self.lang == "js":
                    return f"{w}let {v} = {E(a)};"
                T = self.typ(t)
                if self.lang == "rs":
                    return f"{w}let mut {v}: {T} = {E(a)};"
                if self.lang == "go":
                    return f"{w}var {v} {T} = {E(a)}"
                return f"{w}{T} {v} = {E(a)};"
            case ast.Assign(targets=[v], value=a):
                return f"{w}{E(v)} = {E(a)}{semi}"
            case ast.Expr(value=a):
                return f"{w}{E(a)}{semi}"
            case ast.Return(value=None):
                return f"{w}return{semi}"
            case ast.Return(value=a):
                return f"{w}return {E(a)}{semi}"
            case ast.Continue():
                return f"{w}continue{semi}"
            case ast.Break():
                return f"{w}break{semi}"
            case ast.While(test=c, body=b, orelse=[]):
                kw = "for" if self.lang == "go" else "while"
                return f"{w}{kw} {E(c)} {{\n{self.body(b, depth + 1)}\n{w}}}"
            case ast.If(test=c, body=b, orelse=o):
                s = f"{w}if {E(c)} {{\n{self.body(b, depth + 1)}\n{w}}}"
                return s if not o else s + f" else {{\n{self.body(o, depth + 1)}\n{w}}}"
            case _:
                raise ValueError(ast.dump(n))

    def function(self, n):
        self.local_buffers.clear()
        args = n.args.args
        if self.lang == "js":
            p = ", ".join(a.arg for a in args)
            head = f"function {n.name}({p})"
        elif self.lang == "c":
            p = ", ".join(f"{self.typ(a.annotation)} {a.arg}" for a in args) or "void"
            head = f"static {self.typ(n.returns)} {n.name}({p})"
        elif self.lang == "go":
            p = ", ".join(f"{a.arg} {self.typ(a.annotation)}" for a in args)
            head = f"func {n.name}({p}) {self.typ(n.returns)}"
        else:
            p = ", ".join(f"mut {a.arg}: {self.typ(a.annotation)}" for a in args)
            head = f"fn {n.name}({p}) -> {self.typ(n.returns)}"
        return head + " {\n" + self.body(n.body) + "\n}\n"


PRELUDE = {
    "c": """#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <inttypes.h>
static int32_t imin(int32_t a, int32_t b) { return a < b ? a : b; }
static int32_t imax(int32_t a, int32_t b) { return a > b ? a : b; }
#define min(a,b) _Generic((a)+(b), double: fmin, default: imin)((a),(b))
#define max(a,b) _Generic((a)+(b), double: fmax, default: imax)((a),(b))
static uint32_t xorshift(uint32_t s) { s ^= s << 13; s ^= s >> 17; return s ^ (s << 5); }
""",
    "rs": """#![allow(unused_mut, unused_parens, unused_assignments)]
use std::fs;
use std::time::Instant;
fn xorshift(mut s: u32) -> u32 { s ^= s << 13; s ^= s >> 17; s ^ (s << 5) }
""",
    "go": """package main
import ("encoding/binary"; "fmt"; "math"; "os"; "time")
func xorshift(s uint32) uint32 { s ^= s << 13; s ^= s >> 17; return s ^ (s << 5) }
""",
    "js": """'use strict';
const fs = require('node:fs');
function xorshift(s) { s ^= s << 13; s ^= s >>> 17; return (s ^ (s << 5)) >>> 0; }
""",
}

WRAPPER = {
    "c": """
static double fixture[140159];
static double b[20000], r[3005], t[3000];
static int64_t tick(void) { struct timespec t0; if (clock_gettime(CLOCK_MONOTONIC, &t0)) abort(); return (int64_t)t0.tv_sec * 1000000000 + t0.tv_nsec; }
static uint32_t digest(const double *v, int n) {
    uint32_t h = UINT32_C(2166136261);
    for (int i = 0; i < n; ++i) {
        if (!isfinite(v[i]) || fabs(v[i]) >= 10000.) abort();
        int32_t q = (int32_t)copysign(floor(fabs(v[i]) * 16384. + .5), v[i]);
        h = (h ^ (uint32_t)q) * UINT32_C(16777619);
    }
    return h;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    FILE *f = fopen(argv[1], "rb");
    if (!f) return 2;
    for (int i = 0; i < 140159; ++i) {
        uint64_t bits = 0;
        for (int j = 0; j < 8; ++j) {
            int byte = fgetc(f);
            if (byte == EOF) { fclose(f); return 2; }
            bits |= (uint64_t)(unsigned)byte << (j * 8);
        }
        union { uint64_t bits; double d; } cell = { .bits = bits };
        fixture[i] = cell.d;
    }
    int ended = fgetc(f) == EOF && !ferror(f);
    if (fclose(f) || !ended) return 2;
    int64_t n0 = tick(); rs_batch(fixture, b);
    int64_t n1 = tick(); rrt(fixture+140000, r);
    int64_t n2 = tick(); trajectory(fixture+140048, fixture+140112, fixture+140148, t);
    int64_t n3 = tick();
    if (r[0] < 2.) return 2;
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\\n",
           n1-n0,n2-n1,n3-n2,digest(b,20000),digest(r,3005),digest(t,3000));
    return 0;
}
""",
    "rs": """
fn digest(v: &[f64]) -> u32 {
    let mut h = 2166136261u32;
    for &x in v {
        assert!(x.is_finite() && x.abs() < 10000.0);
        let q = (x.abs() * 16384.0 + 0.5).floor().copysign(x) as i32;
        h = (h ^ q as u32).wrapping_mul(16777619);
    }
    h
}
fn main() {
    let bytes = fs::read(std::env::args_os().nth(1).unwrap()).unwrap();
    assert_eq!(bytes.len(), 140159 * 8);
    let mut f = bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect::<Vec<_>>();
    let (a, rest) = f.split_at_mut(140000);
    let (o, rest) = rest.split_at_mut(48);
    let (h, rest) = rest.split_at_mut(64);
    let (p, d) = rest.split_at_mut(36);
    let (mut b, mut r, mut t) = (vec![0.0; 20000], vec![0.0; 3005], vec![0.0; 3000]);
    let n0 = Instant::now(); rs_batch(a, &mut b);
    let n1 = Instant::now(); rrt(o, &mut r);
    let n2 = Instant::now(); trajectory(h, p, d, &mut t);
    let n3 = Instant::now();
    assert!(r[0] >= 2.0);
    println!("{} {} {} {} {} {}", (n1-n0).as_nanos(), (n2-n1).as_nanos(), (n3-n2).as_nanos(), digest(&b), digest(&r), digest(&t));
}
""",
    "go": """
func digest(v []float64) uint32 {
    h := uint32(2166136261)
    for _, x := range v {
        if math.IsNaN(x) || math.IsInf(x,0) || math.Abs(x) >= 10000.0 { panic("bad lane") }
        q := uint32(int32(math.Copysign(math.Floor(math.Abs(x) * 16384.0 + 0.5),x)))
        h = (h ^ q) * 16777619
    }
    return h
}
func main() {
    bytes, err := os.ReadFile(os.Args[1]); if err != nil || len(bytes) != 140159*8 { panic("bad fixture") }
    f := make([]float64, 140159)
    for i := range f { f[i] = math.Float64frombits(binary.LittleEndian.Uint64(bytes[i*8:])) }
    b, r, t := make([]float64,20000), make([]float64,3005), make([]float64,3000)
    n0 := time.Now(); rs_batch(f[:140000], b)
    n1 := time.Now(); rrt(f[140000:140048], r)
    n2 := time.Now(); trajectory(f[140048:140112], f[140112:140148], f[140148:], t)
    n3 := time.Now()
    if r[0] < 2 { panic("no route") }
    fmt.Println(n1.Sub(n0).Nanoseconds(),n2.Sub(n1).Nanoseconds(),n3.Sub(n2).Nanoseconds(),digest(b),digest(r),digest(t))
}
""",
    "js": """
function digest(v) {
    let h = 2166136261;
    for (const x of v) {
        if (!Number.isFinite(x) || Math.abs(x) >= 10000) throw new Error('bad lane');
        const q = Math.sign(x) * Math.floor(Math.abs(x) * 16384 + 0.5);
        h = Math.imul(h ^ q, 16777619);
    }
    return h >>> 0;
}
const bytes = fs.readFileSync(process.argv[2]);
if (bytes.length !== 140159 * 8) throw new Error('bad fixture');
const f = new Float64Array(140159);
for (let i = 0; i < f.length; ++i) f[i] = bytes.readDoubleLE(i * 8);
// Verify the pose corpus using the same low-word LCG as the fixture generator.
let seed = 987654321;
function draw() { seed = (Math.imul(1664525, seed) + 1013904223) >>> 0; return (seed + 0.5) / 4294967296; }
for (let i = 0; i < 140000; i += 7) {
    const row = [4*draw()-2,4*draw()-2,6*draw()-3,8*draw()-4,8*draw()-4,6*draw()-3,0.5+1.5*draw()];
    for (let j = 0; j < 7; ++j) if (row[j] !== f[i+j]) throw new Error("pose seed mismatch");
}
const a = f.subarray(0, 140000), o = f.subarray(140000,140048), h = f.subarray(140048,140112);
const p = f.subarray(140112,140148), d = f.subarray(140148);
function trial() {
    const b = new Float64Array(20000), r = new Float64Array(3005), t = new Float64Array(3000);
    const n0 = performance.now(); rs_batch(a, b);
    const n1 = performance.now(); rrt(o, r);
    const n2 = performance.now(); trajectory(h, p, d, t);
    const n3 = performance.now();
    if (r[0] < 2) throw new Error('no route');
    return [Math.round((n1-n0)*1e6),Math.round((n2-n1)*1e6),Math.round((n3-n2)*1e6),digest(b),digest(r),digest(t)];
}
// A trajectory is much shorter than the other kernels. Warm it separately so V8's
// optimizing compiler does not compete with the timed call on the same pinned CPU.
const warm = new Float64Array(3000);
for (let i = 0; i < 512; ++i) trajectory(h, p, d, warm);
for (let i = 0; i < 4; ++i) trial();
console.log(...trial());
""",
}


def generate(out):
    tree = ast.parse((HERE / "reference.py").read_text())
    skipped = {"zeros", "izeros", "xorshift"}
    for lang, prelude in PRELUDE.items():
        emit = Native(lang)
        blocks = [emit.function(n) for n in tree.body if isinstance(n, ast.FunctionDef) and n.name not in skipped]
        (out / f"arm.{lang}").write_text(prelude + "\n".join(blocks) + WRAPPER[lang])
    fixture(out / "fixture.bin")


if __name__ == "__main__":
    mode, path = sys.argv[1:]
    if mode == "emit":
        generate(Path(path))
    elif mode == "python":
        python_arm(Path(path))
    else:
        sys.exit("expected: emit DIR or python FIXTURE")
