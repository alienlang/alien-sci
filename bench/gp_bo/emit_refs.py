"""Translate the restricted scalar subset of baseline.py to four benchmark arms.

There is no runtime interpreter in the generated programs. The subset is typed
locals, flat numeric buffers, scalar expressions and structured control flow.
Unexpected syntax fails at generation time rather than silently changing work.
"""
import ast
import pathlib
import sys


BIN = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.FloorDiv: "/", ast.Mod: "%"}
CMP = {ast.Lt: "<", ast.LtE: "<=", ast.Gt: ">", ast.GtE: ">=", ast.Eq: "==", ast.NotEq: "!="}
TYPES = {
    "c": {"int": "int64_t", "float": "double", "bool": "bool", "void": "void", "R": "const double *", "W": "double *"},
    "go": {"int": "int", "float": "float64", "bool": "bool", "void": "", "R": "[]float64", "W": "[]float64"},
    "rs": {"int": "i64", "float": "f64", "bool": "bool", "void": "()", "R": "&[f64]", "W": "&mut [f64]"},
}
MATH = {"sqrt": "Sqrt", "exp": "Exp", "log": "Log", "sin": "Sin", "cos": "Cos", "erf": "Erf"}
RUST_MATH = {"log": "ln", "erf": "erf", "isfinite": "is_finite"}


def annot(node):
    if isinstance(node, ast.Name):
        return node.id
    assert isinstance(node, ast.Constant) and node.value is None
    return "void"


class Emit:
    def __init__(self, lang, funcs):
        self.lang = lang
        self.funcs = {f.name: [annot(x.annotation) for x in f.args.args] for f in funcs}
        self.lines = []
        self.depth = 0
        self.args = set()

    def out(self, text):
        self.lines.append("    " * self.depth + text)

    def call(self, f, nodes):
        l = self.lang
        values = [self.expr(x) for x in nodes]
        a = ", ".join(values)
        if f == "alloc":
            return {"c": f"alloc({a})", "go": f"make([]float64, {a})", "rs": f"vec![0.0; {a} as usize]", "js": f"new Float64Array({a})"}[l]
        if f == "release":
            return f"free({a})" if l == "c" else ""
        if f == "float":
            return {"c": f"((double)({a}))", "go": f"float64({a})", "rs": f"({a} as f64)", "js": f"({a})"}[l]
        if f in MATH or f == "isfinite":
            if l == "go":
                return f"finite({a})" if f == "isfinite" else f"math.{MATH[f]}({a})"
            if l == "rs":
                return f"(unsafe {{ erf({a}) }})" if f == "erf" else f"(({a}) as f64).{RUST_MATH.get(f, f)}()"
            if l == "js":
                j = {"isfinite": "Number.isFinite", "erf": "erf"}.get(f, f"Math.{f}")
                return f"{j}({a})"
            return f"{f}({a})"
        if l == "rs":
            for i, (kind, name) in enumerate(zip(self.funcs[f], values)):
                if kind in ("R", "W") and name not in self.args:
                    values[i] = ("&" if kind == "R" else "&mut ") + name
            a = ", ".join(values)
        return f"{f}({a})"

    def expr(self, n):
        l, e = self.lang, self.expr
        if isinstance(n, ast.Constant):
            return str(n.value).lower() if isinstance(n.value, bool) else repr(n.value)
        if isinstance(n, ast.Name):
            return n.id
        if isinstance(n, ast.Subscript):
            i = e(n.slice)
            return f"{e(n.value)}[{f'({i}) as usize' if l == 'rs' else i}]"
        if isinstance(n, ast.Call):
            return self.call(n.func.id, n.args)
        if isinstance(n, ast.BinOp):
            v = f"({e(n.left)} {BIN[type(n.op)]} {e(n.right)})"
            return f"Math.trunc({v})" if l == "js" and isinstance(n.op, ast.FloorDiv) else v
        if isinstance(n, ast.UnaryOp):
            return ("!" if isinstance(n.op, ast.Not) else "-") + f"({e(n.operand)})"
        if isinstance(n, ast.Compare):
            assert len(n.ops) == 1
            return f"({e(n.left)} {CMP[type(n.ops[0])]} {e(n.comparators[0])})"
        if isinstance(n, ast.BoolOp):
            op = " && " if isinstance(n.op, ast.And) else " || "
            return f"({op.join(map(e, n.values))})"
        if isinstance(n, ast.IfExp):
            test, a, b = e(n.test), e(n.body), e(n.orelse)
            if l == "rs":
                return f"(if {test} {{ {a} }} else {{ {b} }})"
            if l == "go":
                # This baseline uses conditional expressions only for f64 values.
                return f"func() float64 {{ if {test} {{ return {a} }}; return {b} }}()"
            return f"({test} ? {a} : {b})"
        raise ValueError(ast.dump(n))

    def block(self, body):
        self.depth += 1
        for stmt in body:
            self.stmt(stmt)
        self.depth -= 1

    def stmt(self, n):
        l, e, out = self.lang, self.expr, self.out
        end = "" if l == "go" else ";"
        if isinstance(n, ast.AnnAssign):
            name, ty, v = e(n.target), annot(n.annotation), e(n.value)
            if l == "rs":
                typ = "Vec<f64>" if ty == "W" else TYPES[l][ty]
                out(f"let mut {name}: {typ} = {v};")
            elif l == "go":
                out(f"var {name} {TYPES[l][ty]} = {v}")
            elif l == "c":
                out(f"{TYPES[l][ty]} {name} = {v};")
            else:
                out(f"let {name} = {v};")
        elif isinstance(n, ast.Assign):
            out(f"{e(n.targets[0])} = {e(n.value)}{end}")
        elif isinstance(n, ast.AugAssign):
            out(f"{e(n.target)} {BIN[type(n.op)]}= {e(n.value)}{end}")
        elif isinstance(n, ast.Return):
            out("return" + (" " + e(n.value) if n.value is not None else "") + end)
        elif isinstance(n, ast.Break):
            out("break" + end)
        elif isinstance(n, ast.Expr):
            v = e(n.value)
            if v:
                out(v + end)
        elif isinstance(n, ast.If):
            test = e(n.test)
            condition = test if test.startswith("(") and test.endswith(")") else f"({test})"
            out(f"if {condition} {{")
            self.block(n.body)
            if n.orelse:
                out("} else {")
                self.block(n.orelse)
            out("}")
        elif isinstance(n, ast.While):
            kw = "for" if l == "go" else "while"
            out(f"{kw} ({e(n.test)}) {{")
            self.block(n.body)
            out("}")
        elif isinstance(n, ast.For):
            v = e(n.target)
            a, b = map(e, n.iter.args)
            if l == "rs":
                out(f"for {v} in ({a})..({b}) {{")
            elif l == "go":
                out(f"for {v} := {a}; {v} < {b}; {v}++ {{")
            else:
                ty = "int64_t" if l == "c" else "let"
                out(f"for ({ty} {v} = {a}; {v} < {b}; ++{v}) {{")
            self.block(n.body)
            out("}")
        else:
            raise ValueError(ast.dump(n))

    def function(self, f):
        l = self.lang
        names = [a.arg for a in f.args.args]
        self.args = set(names)
        name, rt = f.name, annot(f.returns)
        types = self.funcs[name]
        if l == "js":
            signature = f"function {name}({', '.join(names)})"
        else:
            pairs = list(zip(names, [TYPES[l][t] for t in types]))
            ret = TYPES[l][rt]
            if l == "c":
                signature = f"static {ret} {name}({', '.join(t + ' ' + n for n, t in pairs) or 'void'})"
            elif l == "rs":
                signature = f"fn {name}({', '.join(n + ': ' + t for n, t in pairs)}) -> {ret}"
            else:
                signature = f"func {name}({', '.join(n + ' ' + t for n, t in pairs)}) {ret}".rstrip()
        self.out(signature + " {")
        self.block(f.body)
        self.out("}")
        self.out("")


HEAD = {
    "c": '''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static double *alloc(int64_t n) {
    double *p = calloc((size_t)n, sizeof(*p));
    if (!p) abort();
    return p;
}
''',
    "go": '''package main
import ("fmt"; "math"; "os"; "time")
func finite(v float64) bool { return !math.IsNaN(v) && !math.IsInf(v, 0) }
''',
    "rs": '''#![allow(unused_mut, unused_parens, unused_variables)]
use std::time::Instant;
#[link(name = "m")]
extern "C" { fn erf(x: f64) -> f64; }
''',
    "js": '''"use strict";
// Positive-term central series; for |z| <= 8 it does not cancel internally.
function erf(x) {
    const y = x * x;
    let t = x, s = x;
    for (let n = 1; n <= 120; ++n) {
        t *= 2 * y / (2 * n + 1);
        s += t;
        if (Math.abs(t) <= Math.abs(s) * 1e-17) break;
    }
    return (1.1283791670955126 * Math.exp(-y)) * s;
}
''',
}

TAIL = {
    "c": r'''
static int64_t q(double v, double scale) {
    if (!isfinite(v) || fabs(v) > 1e9) abort();
    return (int64_t)(v * scale + (v < 0 ? -0.5 : 0.5));
}
static double tick(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return (double)t.tv_sec * 1000.0 + (double)t.tv_nsec * 1e-6;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    int kind = strcmp(argv[1], "exact") == 0 ? 0 : strcmp(argv[1], "sparse") == 0 ? 1 : 2;
    if (kind == 2 && strcmp(argv[1], "branin") != 0) return 2;
    double out[3] = {0};
    double start = tick();
    if (kind == 0) exact(out); else if (kind == 1) sparse(out); else bayes(out);
    double ms = tick() - start;
    double scale = kind == 0 ? 100.0 : kind == 1 ? 1e6 : 1e5;
    printf("%s %.6f %" PRId64 ":%" PRId64, argv[1], ms, q(out[0], scale), kind == 2 ? (int64_t)out[1] : q(out[1], scale));
    if (kind != 2) printf(":%" PRId64, kind == 0 ? (int64_t)out[2] : q(out[2], scale));
    puts("");
    return 0;
}
''',
    "go": '''
func main() {
    work := os.Args[1]
    out := make([]float64, 3)
    start := time.Now()
    switch work {
        case "exact": exact(out)
        case "sparse": sparse(out)
        case "branin": bayes(out)
        default: os.Exit(2)
    }
    ms := float64(time.Since(start).Nanoseconds()) / 1e6
    scale := map[string]float64{"exact": 100, "sparse": 1e6, "branin": 1e5}[work]
    q := func(v float64) int64 { return int64(math.Round(v * scale)) }
    switch work {
        case "exact": fmt.Printf("%s %.6f %d:%d:%d\\n", work, ms, q(out[0]), q(out[1]), int(out[2]))
        case "sparse": fmt.Printf("%s %.6f %d:%d:%d\\n", work, ms, q(out[0]), q(out[1]), q(out[2]))
        default: fmt.Printf("%s %.6f %d:%d\\n", work, ms, q(out[0]), int(out[1]))
    }
}
''',
    "rs": '''
fn main() {
    let work = std::env::args().nth(1).expect("workload");
    let mut out = [0.0; 3];
    let start = Instant::now();
    match work.as_str() {
        "exact" => exact(&mut out), "sparse" => sparse(&mut out), "branin" => bayes(&mut out),
        _ => std::process::exit(2),
    }
    let ms = start.elapsed().as_secs_f64() * 1000.0;
    let scale = match work.as_str() { "exact" => 100.0, "sparse" => 1e6, _ => 1e5 };
    let q = |v: f64| (v * scale).round() as i64;
    match work.as_str() {
        "exact" => println!("{} {:.6} {}:{}:{}", work, ms, q(out[0]), q(out[1]), out[2] as i64),
        "sparse" => println!("{} {:.6} {}:{}:{}", work, ms, q(out[0]), q(out[1]), q(out[2])),
        _ => println!("{} {:.6} {}:{}", work, ms, q(out[0]), out[1] as i64),
    }
}
''',
    "js": '''
const work = process.argv[2];
const choice = {exact, sparse, branin: bayes}[work];
if (!choice) process.exit(2);
const out = new Float64Array(3);
// Warm the same V8 process that produces the sample, not just an earlier process.
for (let i = 0; i < 2; ++i) choice(out);
const start = process.hrtime.bigint();
choice(out);
const ms = Number(process.hrtime.bigint() - start) / 1e6;
const scale = {exact: 100, sparse: 1e6, branin: 1e5}[work];
const q = v => Math.trunc(v * scale + (v < 0 ? -0.5 : 0.5));
const stamp = work === "branin" ? [q(out[0]), out[1]] : [q(out[0]), q(out[1]), work === "sparse" ? q(out[2]) : out[2]];
console.log(`${work} ${ms.toFixed(6)} ${stamp.join(":")}`);
''',
}


def main():
    source, output = map(pathlib.Path, sys.argv[1:])
    funcs = []
    for f in ast.parse(source.read_text()).body:
        if not isinstance(f, ast.FunctionDef):
            continue
        if f.name == "_main":
            break
        if f.name not in ("alloc", "release"):
            funcs.append(f)
    for target in HEAD:
        e = Emit(target, funcs)
        for f in funcs:
            e.function(f)
        (output / f"baseline.{target}").write_text(HEAD[target] + "\n".join(e.lines) + TAIL[target])


if __name__ == "__main__":
    main()
