"""Emit dependency-free C, Go, Rust and JavaScript comparison arms.

The annotated, deliberately small scalar subset lives in baseline.py and is also
run by the Python/NumPy arm. Only packed-array primitives and process entry
points differ by language. This prevents threshold/iteration and workload drift.
"""
import ast
from pathlib import Path
import sys


TYPES = {
    "c": {"i": "int", "f": "double", "b": "bool", "u": "uint32_t", "None": "void", "r": "double *"},
    "go": {"i": "int", "f": "float64", "b": "bool", "u": "uint32", "None": "", "r": "[]float64"},
    "rs": {"i": "i32", "f": "f64", "b": "bool", "u": "u32", "None": "()", "r": "Vec<f64>"},
    "js": {},
}
NATIVE = {
    "alloc": ("v", ["i"]), "dot": ("f", ["v", "i", "v", "i", "i"]),
    "rotate": ("None", ["w", "i", "i", "i", "f", "f"]),
    "axpy": ("None", ["w", "i", "v", "i", "i", "f"]),
    "trans": ("v", ["v", "i", "i"]), "mm": ("v", ["v", "v", "i", "i", "i"]),
    "lcg": ("u", ["u"]), "jhash": ("u", ["u", "i"]), "need": ("None", ["b"]),
    "min": ("i", ["i", "i"]), "max": ("f", ["f", "f"]), "abs": ("f", ["f"]),
    "math.sqrt": ("f", ["f"]), "fl": ("f", ["i"]), "trunc": ("i", ["f"]), "arr": ("v", []),
}
SYMBOLS = {
    ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.FloorDiv: "/", ast.RShift: ">>", ast.Mod: "%",
    ast.Lt: "<", ast.Gt: ">", ast.LtE: "<=", ast.GtE: ">=", ast.Eq: "==", ast.NotEq: "!=",
    ast.Not: "!", ast.USub: "-", ast.And: " && ", ast.Or: " || ",
}


def name(n):
    if isinstance(n, ast.Name):
        return n.id
    if isinstance(n, ast.Attribute):
        return name(n.value)+"."+n.attr
    if isinstance(n, ast.Constant) and n.value is None:
        return "None"
    raise ValueError(ast.dump(n))


class Emit:
    def __init__(self, lang, functions):
        self.lang = lang
        self.sigs = NATIVE | {n.name: (name(n.returns), [name(a.annotation) for a in n.args.args]) for n in functions}
        self.funcs = functions
        self.code = []
        self.indent = 0
        self.params = {}
        self.vars = {}

    def add(self, s=""):
        self.code.append("    "*self.indent+s)

    def ty(self, t, param=False):
        if t not in ("v", "w"):
            return TYPES[self.lang][t]
        if not param:
            return TYPES[self.lang]["r"]
        return {"rs": "&[f64]" if t == "v" else "&mut [f64]",
                "go": "[]float64", "c": "const double *" if t == "v" else "double *"}[self.lang]

    def typeof(self, n):
        if isinstance(n, ast.Constant):
            return {float: "f", int: "i", bool: "b"}[type(n.value)]
        if isinstance(n, ast.Name):
            return self.vars[n.id]
        if isinstance(n, ast.Call):
            return self.sigs[name(n.func)][0]
        if isinstance(n, ast.Subscript):
            return "f"
        if isinstance(n, ast.IfExp):
            return self.typeof(n.body)
        if isinstance(n, (ast.Compare, ast.BoolOp)):
            return "b"
        if isinstance(n, (ast.BinOp, ast.UnaryOp)):
            return self.typeof(n.left if isinstance(n, ast.BinOp) else n.operand)
        raise ValueError(ast.dump(n))

    def arg(self, node, t):
        e = self.expr(node)
        if self.lang == "rs" and t in ("v", "w"):
            p = self.params.get(node.id) if isinstance(node, ast.Name) else None
            if p is None:
                return ("&" if t == "v" else "&mut ")+e
            if p == "w":
                return ("&*" if t == "v" else "&mut *")+e
        return e

    def expr(self, n):
        L = self.lang
        if isinstance(n, ast.Name):
            return n.id
        if isinstance(n, ast.Constant):
            return str(n.value).lower()
        if isinstance(n, ast.Subscript):
            idx = self.expr(n.slice)
            return self.expr(n.value)+"["+(f"({idx}) as usize" if L == "rs" else idx)+"]"
        if isinstance(n, ast.BinOp):
            a, b0 = self.expr(n.left), self.expr(n.right)
            if L == "js" and isinstance(n.op, ast.FloorDiv):
                return f"Math.trunc(({a})/({b0}))"
            op = ">>>" if L == "js" and isinstance(n.op, ast.RShift) else SYMBOLS[type(n.op)]
            return f"({a} {op} {b0})"
        if isinstance(n, ast.UnaryOp):
            return f"({SYMBOLS[type(n.op)]}{self.expr(n.operand)})"
        if isinstance(n, ast.BoolOp):
            return "("+SYMBOLS[type(n.op)].join(self.expr(x) for x in n.values)+")"
        if isinstance(n, ast.Compare):
            assert len(n.ops) == 1
            op = SYMBOLS[type(n.ops[0])]
            if L == "js" and op in ("==", "!="):
                op += "="
            return f"({self.expr(n.left)} {op} {self.expr(n.comparators[0])})"
        if isinstance(n, ast.IfExp):
            s, a, b0 = self.expr(n.test), self.expr(n.body), self.expr(n.orelse)
            if L == "rs":
                return f"(if {self.cond(n.test)} {{ {a} }} else {{ {b0} }})"
            if L == "go":
                return f"func() {self.ty(self.typeof(n))} {{ if {s} {{ return {a} }}; return {b0} }}()"
            return f"({s} ? {a} : {b0})"
        if isinstance(n, ast.Call):
            fn = name(n.func)
            if fn == "arr":
                vals = ", ".join(self.expr(x) for x in n.args)
                return {"c": f"arr((double[]){{{vals}}}, {len(n.args)})", "go": f"[]float64{{{vals}}}",
                        "rs": f"vec![{vals}]", "js": f"Float64Array.of({vals})"}[L]
            _, ts = self.sigs[fn]
            assert len(n.args) == len(ts), fn
            code = [self.arg(x, t) for x, t in zip(n.args, ts)]
            if fn == "fl":
                return {"c": f"((double)({code[0]}))", "go": f"float64({code[0]})",
                        "rs": f"(({code[0]}) as f64)", "js": code[0]}[L]
            if fn == "trunc":
                return {"c": f"((int)({code[0]}))", "go": f"int({code[0]})",
                        "rs": f"(({code[0]}) as i32)", "js": f"Math.trunc({code[0]})"}[L]
            fn = {
                "c": {"math.sqrt": "sqrt", "abs": "fabs", "max": "fmax", "min": "imin"},
                "go": {"math.sqrt": "math.Sqrt", "abs": "math.Abs", "max": "math.Max"},
                "rs": {"math.sqrt": "f64::sqrt", "abs": "f64::abs", "max": "f64::max", "min": "std::cmp::min"},
                "js": {"math.sqrt": "Math.sqrt", "abs": "Math.abs", "max": "Math.max", "min": "Math.min"},
            }[L].get(fn, fn)
            return fn+"("+", ".join(code)+")"
        raise ValueError(ast.dump(n))

    def cond(self, expr):
        s = self.expr(expr)
        # Strip only a wrapper known to have been emitted by expr().
        if isinstance(expr, (ast.Compare, ast.BoolOp, ast.UnaryOp)):
            return s[1:-1]
        return s

    def body(self, body):
        self.indent += 1
        for stmt in body:
            self.stmt(stmt)
        self.indent -= 1

    def stmt(self, n):
        L = self.lang
        E = self.expr
        semi = "" if L == "go" else ";"
        if isinstance(n, ast.AnnAssign):
            k, t = name(n.target), name(n.annotation)
            self.vars[k] = t
            prefix = {"c": lambda: self.ty(t)+" "+k,
                      "go": lambda: f"var {k} {self.ty(t)}",
                      "rs": lambda: f"let mut {k}: {self.ty(t)}",
                      "js": lambda: f"let {k}"}[L]()
            self.add(f"{prefix} = {E(n.value)}"+semi)
        elif isinstance(n, ast.Assign):
            self.add(f"{E(n.targets[0])} = {E(n.value)}"+semi)
        elif isinstance(n, ast.AugAssign):
            self.add(f"{E(n.target)} {SYMBOLS[type(n.op)]}= {E(n.value)}"+semi)
        elif isinstance(n, ast.Expr):
            self.add(E(n.value)+semi)
        elif isinstance(n, ast.Return):
            self.add("return "+E(n.value)+semi)
        elif isinstance(n, ast.Break):
            self.add("break"+semi)
        elif isinstance(n, (ast.If, ast.While)):
            self.branch(n)
        elif isinstance(n, ast.For):
            self.loop(n)
        else:
            raise ValueError(ast.dump(n))

    def branch(self, n, continuation=False):
        L = self.lang
        lead = ("} else if" if continuation else "if") if isinstance(n, ast.If) else "while"
        if L == "go" and isinstance(n, ast.While):
            lead = "for"
        cond = self.cond(n.test)
        self.add(f"{lead} "+(f"({cond})" if L in ("c", "js") else cond)+" {")
        self.body(n.body)
        if len(n.orelse) == 1 and isinstance(n.orelse[0], ast.If):
            self.branch(n.orelse[0], True)
            return
        if n.orelse:
            self.add("} else {")
            self.body(n.orelse)
        self.add("}")

    def loop(self, n):
        L = self.lang
        args = n.iter.args
        asc = len(args) < 3
        if not asc:
            assert isinstance(args[2], ast.UnaryOp) and args[2].operand.value == 1
        lo, hi = ("0", self.expr(args[0])) if len(args) == 1 else tuple(self.expr(x) for x in args[:2])
        k = n.target.id
        self.vars[k] = "i"
        inc = "++" if asc else "--"
        c = "<" if asc else ">"
        head = {"c": f"for (int {k} = {lo}; {k} {c} {hi}; {k}{inc})",
                "go": f"for {k} := {lo}; {k} {c} {hi}; {k}{inc}",
                "js": f"for (let {k} = {lo}; {k} {c} {hi}; {k}{inc})",
                "rs": f"for {k} in ({lo}..{hi})" if asc else f"for {k} in (({hi}+1)..({lo}+1)).rev()"}[L]
        self.add(head+" {")
        self.body(n.body)
        self.add("}")

    def header(self, n):
        L = self.lang
        if L == "js":
            return f"function {n.name}("+", ".join(self.params)+")"
        ret, _ = self.sigs[n.name]
        ret = self.ty(ret)
        bind = lambda k, t: {"rs": f"{k}: {self.ty(t, True)}", "go": f"{k} {self.ty(t, True)}",
                             "c": f"{self.ty(t, True)} {k}"}[L]
        args = ", ".join(bind(k, t) for k, t in self.params.items())
        if L == "rs":
            return f"fn {n.name}({args})"+(f" -> {ret}" if ret != "()" else "")
        if L == "go":
            return f"func {n.name}({args})"+(f" {ret}" if ret else "")
        return f"static {ret} {n.name}({args or 'void'})"

    def run(self):
        for n in self.funcs:
            self.params = {a.arg: name(a.annotation) for a in n.args.args}
            self.vars = self.params.copy()
            self.add(self.header(n)+" {")
            self.body(n.body)
            self.add("}")
            self.add()
        return "\n".join(self.code)


PRELUDE = {
    "c": r'''/* Generated from baseline.py. Do not edit. */
#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static void *blocks[4096];
static int used;
static void need(bool ok) { if (!ok) abort(); }
static void clear(void) {
    while (used > 0) { free(blocks[--used]); blocks[used] = NULL; }
}
static double *alloc(int n) {
    need(n >= 0 && used < 4096);
    double *p = calloc((size_t)(n == 0 ? 1 : n), sizeof(*p));
    need(p != NULL);
    blocks[used++] = p;
    return p;
}
static double *arr(const double *p, int n) {
    double *v = alloc(n);
    memcpy(v, p, (size_t)n*sizeof(*v));
    return v;
}
static uint32_t lcg(uint32_t x) { return UINT32_C(1664525)*x + UINT32_C(1013904223); }
static uint32_t jhash(uint32_t h, int q) { return (h*UINT32_C(65599)+(uint32_t)q)&UINT32_C(2147483647); }
static int imin(int a, int b) { return a < b ? a : b; }
static double dot(const double *a, int p, const double *b, int q, int n) {
    double s = 0.0;
    for (int i=0; i<n; ++i) s += a[p+i]*b[q+i];
    return s;
}
static void axpy(double *a, int p, const double *b, int q, int n, double s) {
    for (int i=0; i<n; ++i) a[p+i] += s*b[q+i];
}
static void rotate(double *a, int p, int q, int n, double c, double s) {
    for (int i=0; i<n; ++i) {
        double x = a[p+i], y = a[q+i];
        a[p+i] = c*x-s*y;
        a[q+i] = s*x+c*y;
    }
}
static double *trans(const double *a, int rows, int cols) {
    double *b = alloc(rows*cols);
    for (int i=0; i<rows; ++i) for (int j=0; j<cols; ++j) b[j*rows+i] = a[i*cols+j];
    return b;
}
static double *mm(const double *a, const double *b, int rows, int inner, int cols) {
    double *bt = trans(b, inner, cols), *q = alloc(rows*cols);
    for (int i=0; i<rows; ++i) for (int j=0; j<cols; ++j) q[i*cols+j] = dot(a,i*inner,bt,j*inner,inner);
    return q;
}
''',
    "go": '''// Generated from baseline.py. Do not edit.
package main
import ("fmt"; "math"; "os"; "time")
func alloc(n int) []float64 { return make([]float64,n) }
func need(ok bool) { if !ok { panic("invalid benchmark factorization") } }
func lcg(x uint32) uint32 { return 1664525*x+1013904223 }
func jhash(h uint32, q int) uint32 { return (h*65599+uint32(q))&2147483647 }
func dot(a []float64,p int,b []float64,q,n int) float64 {
    s:=0.0
    for i:=0;i<n;i++ { s+=a[p+i]*b[q+i] }
    return s
}
func axpy(a []float64,p int,b []float64,q,n int,s float64) {
    for i:=0;i<n;i++ { a[p+i]+=s*b[q+i] }
}
func rotate(a []float64,p,q,n int,c,s float64) {
    for i:=0;i<n;i++ { x,y:=a[p+i],a[q+i]; a[p+i]=c*x-s*y; a[q+i]=s*x+c*y }
}
func trans(a []float64, rows,cols int) []float64 {
    b:=alloc(rows*cols)
    for i:=0;i<rows;i++ { for j:=0;j<cols;j++ { b[j*rows+i]=a[i*cols+j] } }
    return b
}
func mm(a,b []float64, rows,inner,cols int) []float64 {
    at,q:=trans(b,inner,cols),alloc(rows*cols)
    for i:=0;i<rows;i++ { for j:=0;j<cols;j++ { q[i*cols+j]=dot(a,i*inner,at,j*inner,inner) } }
    return q
}
''',
    "rs": '''// Generated from baseline.py. Do not edit.
#![allow(unused_mut, unused_parens)]
fn alloc(n: i32) -> Vec<f64> { vec![0.0; n as usize] }
fn need(ok: bool) { assert!(ok, "invalid benchmark factorization"); }
fn lcg(x: u32) -> u32 { x.wrapping_mul(1664525).wrapping_add(1013904223) }
fn jhash(h: u32, q: i32) -> u32 { h.wrapping_mul(65599).wrapping_add(q as u32)&2147483647 }
fn dot(a: &[f64],p: i32,b: &[f64],q: i32,n: i32) -> f64 {
    let (p,q,n)=(p as usize,q as usize,n as usize);
    a[p..p+n].iter().zip(&b[q..q+n]).map(|(x,y)| x*y).sum()
}
fn axpy(a: &mut [f64],p: i32,b: &[f64],q: i32,n: i32,s: f64) {
    let (p,q,n)=(p as usize,q as usize,n as usize);
    for (x,y) in a[p..p+n].iter_mut().zip(&b[q..q+n]) { *x+=s*y; }
}
fn rotate(a: &mut [f64],p: i32,q: i32,n: i32,c: f64,s: f64) {
    for i in 0..n { let p=(p+i) as usize; let q=(q+i) as usize;
        let (x,y)=(a[p],a[q]); a[p]=c*x-s*y; a[q]=s*x+c*y; }
}
fn trans(a: &[f64],rows: i32,cols: i32) -> Vec<f64> {
    let mut b=alloc(rows*cols);
    for i in 0..rows { for j in 0..cols { b[(j*rows+i) as usize]=a[(i*cols+j) as usize]; } }
    b
}
fn mm(a: &[f64],b: &[f64],rows: i32,inner: i32,cols: i32) -> Vec<f64> {
    let bt=trans(b,inner,cols); let mut q=alloc(rows*cols);
    for i in 0..rows { for j in 0..cols { q[(i*cols+j) as usize]=dot(a,i*inner,&bt,j*inner,inner); } }
    q
}
''',
    "js": '''// Generated from baseline.py. Do not edit.
"use strict";
function alloc(n) { return new Float64Array(n); }
function need(ok) { if (!ok) throw new Error("invalid benchmark factorization"); }
function lcg(x) { return (Math.imul(1664525,x)+1013904223)>>>0; }
function jhash(h,q) { return (Math.imul(h,65599)+q)&2147483647; }
function dot(a,p,b,q,n) { let s=0.0; for(let i=0;i<n;i++) s+=a[p+i]*b[q+i]; return s; }
function axpy(a,p,b,q,n,s) { for(let i=0;i<n;i++) a[p+i]+=s*b[q+i]; }
function rotate(a,p,q,n,c,s) {
  for(let i=0;i<n;i++){const x=a[p+i], y=a[q+i]; a[p+i]=c*x-s*y; a[q+i]=s*x+c*y;}
}
function trans(a,rows,cols) {
  const b=alloc(rows*cols);
  for(let i=0;i<rows;i++) for(let j=0;j<cols;j++) b[j*rows+i]=a[i*cols+j];
  return b;
}
function mm(a,b,rows,inner,cols) {
  const bt=trans(b,inner,cols), q=alloc(rows*cols);
  for(let i=0;i<rows;i++) for(let j=0;j<cols;j++) q[i*cols+j]=dot(a,i*inner,bt,j*inner,inner);
  return q;
}
''',
}

POSTLUDE = {
    "c": r'''
static int64_t nanos(void) {
    struct timespec t;
    need(clock_gettime(CLOCK_MONOTONIC, &t) == 0);
    return (int64_t)t.tv_sec*INT64_C(1000000000) + (int64_t)t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    uint32_t (*work)(void) = !strcmp(argv[1], "dmd") ? dmd_work : !strcmp(argv[1], "sindy") ? sindy_work
        : !strcmp(argv[1], "subspace") ? subspace_work : NULL;
    if (!work) return 2;
    uint32_t a=work(); clear();
    uint32_t b=work(); clear();
    int64_t start=nanos();
    uint32_t h=work(); clear();
    double ms=(double)(nanos()-start)/1e6;
    need(a==b && a==h);
    printf("CHECK %" PRIu32 " %.9f\n", h, ms);
    return 0;
}
''',
    "go": '''
func main() {
    w:=map[string]func() uint32{"dmd": dmd_work,"sindy": sindy_work,"subspace": subspace_work}[os.Args[1]]
    a,b:=w(),w(); start:=time.Now(); c:=w(); ms:=float64(time.Since(start).Nanoseconds())/1e6
    need(a==b && a==c); fmt.Printf("CHECK %d %.9f\\n",c,ms)
}
''',
    "rs": '''
fn main() {
    let w = match std::env::args().nth(1).as_deref() {
      Some("dmd") => dmd_work, Some("sindy") => sindy_work, Some("subspace") => subspace_work,
      _ => panic!("unknown benchmark workload"),
    };
    let a=w(); let b=w(); let start=std::time::Instant::now(); let c=w(); let ms=start.elapsed().as_secs_f64()*1e3;
    need(a==b && a==c); println!("CHECK {} {:.9}",c,ms);
}
''',
    "js": '''
const w = {dmd:dmd_work,sindy:sindy_work,subspace:subspace_work}[process.argv[2]];
const a=w(), b=w(), start=performance.now(), c=w(), ms=performance.now()-start;
need(a===b && a===c); console.log(`CHECK ${c} ${ms.toFixed(9)}`);
''',
}


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in TYPES:
        raise SystemExit("usage: baseline_emit.py {c|go|rs|js} OUTPUT")
    lang = sys.argv[1]
    core = []
    found = False
    for node in ast.parse(Path(__file__).with_name("baseline.py").read_text()).body:
        if isinstance(node, ast.FunctionDef):
            if node.name == "noise":
                found = True
            if node.name == "arr":
                break
            if found:
                core.append(node)
    if not found:
        raise ValueError("missing portable baseline core")
    Path(sys.argv[2]).write_text(PRELUDE[lang]+"\n"+Emit(lang, core).run()+POSTLUDE[lang])


if __name__ == "__main__":
    main()
