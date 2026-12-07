"""Transliterate the typed benchmark kernels into standalone C11, Rust, Go and JS.

This intentionally small emitter supports only the expression/statement subset
used in baseline.py. It does no algebraic rewriting. Each generated program
executes its own scalar math and typed fixed-size workspaces, with no FFI.
"""
import argparse
import ast
from pathlib import Path


class Emit:
    types = {'c': ('int64_t', 'double', 'F64', 'Trace'), 'rs': ('i64', 'f64', 'F64', 'Vec<f64>'),
             'go': ('int64', 'float64', 'F64', '[]float64'), 'js': ('', '', '', '')}
    names = ('int', 'float', 'F64', 'Trace')
    ops = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.Mod: '%',
           ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>=', ast.Eq: '==', ast.NotEq: '!='}

    def __init__(self, lang):
        self.lang = lang
        self.lines = []

    def ty(self, name):
        return self.types[self.lang][self.names.index(name)]

    def arr(self, xs):
        items = ', '.join(self.expr(x) for x in xs)
        if self.lang == 'c':
            return f'((F64){{{{{items}}}}})'
        if self.lang == 'rs':
            return f'packed(&[{items}])'
        if self.lang == 'go':
            return f'F64{{{items}}}'
        return f'new Float64Array([{items}])'

    def call(self, name, args):
        if name in ('int', 'float'):
            value = args[0]
            if self.lang == 'js':
                return f'Math.trunc({value})' if name == 'int' else value
            if self.lang == 'c':
                return f'(({self.ty(name)})({value}))'
            if self.lang == 'rs':
                return f'(({value}) as {self.ty(name)})'
            return f'{self.ty(name)}({value})'
        if name in ('abs', 'sin', 'cos', 'sqrt', 'atan2', 'cbrt'):
            if self.lang == 'c' and name == 'abs':
                name = 'fabs'
            if self.lang == 'go':
                name = 'math.' + name.title()
            if self.lang == 'js':
                name = 'Math.' + name
        return name + '(' + ', '.join(args) + ')'

    def expr(self, node):
        match node:
            case ast.Constant(value=v) if type(v) in (int, float):
                return repr(v)
            case ast.Name(id=n):
                return n
            case ast.List(elts=xs):
                return self.arr(xs)
            case ast.BinOp(left=a, op=op, right=b):
                return f'({self.expr(a)} {self.ops[type(op)]} {self.expr(b)})'
            case ast.UnaryOp(op=ast.USub(), operand=x):
                return f'(-{self.expr(x)})'
            case ast.Compare(left=a, ops=[op], comparators=[b]):
                return f'({self.expr(a)} {self.ops[type(op)]} {self.expr(b)})'
            case ast.BoolOp(op=op, values=xs):
                return '(' + (' && ' if isinstance(op, ast.And) else ' || ').join(map(self.expr, xs)) + ')'
            case ast.Call(func=ast.Name(id=n), args=args, keywords=[]):
                return self.call(n, [self.expr(x) for x in args])
            case ast.Subscript(value=x, slice=i):
                a, b = self.expr(x), self.expr(i)
                if self.lang == 'c':
                    return f'{a}.v[{b}]'
                if self.lang == 'rs':
                    return f'{a}[({b}) as usize]'
                return f'{a}[{b}]'
            case ast.IfExp(test=t, body=a, orelse=b):
                cond, yes, no = (self.expr(x) for x in (t, a, b))
                if self.lang == 'rs':
                    return f'(if {cond} {{ {yes} }} else {{ {no} }})'
                if self.lang == 'go':
                    fn = 'pick_int' if all(self.is_int(x) for x in (a, b)) else 'pick_float'
                    # Go eagerly evaluates call arguments; use a closure for branch-local indexing/division.
                    ty = 'int64' if fn == 'pick_int' else 'float64'
                    return f'func() {ty} {{ if {cond} {{ return {yes} }}; return {no} }}()'
                return f'({cond} ? {yes} : {no})'
        raise ValueError(f'unsupported expression: {ast.dump(node)}')

    @staticmethod
    def is_int(x):
        return (isinstance(x, ast.Constant) and type(x.value) is int or
                isinstance(x, ast.UnaryOp) and Emit.is_int(x.operand))

    def put(self, level, text):
        self.lines.append('    ' * level + text)

    def decl(self, name, kind, value):
        if self.lang == 'rs':
            return f'let mut {name}: {self.ty(kind)} = {value}'
        if self.lang == 'js':
            return f'let {name} = {value}'
        if self.lang == 'go':
            return f'var {name} {self.ty(kind)} = {value}'
        return f'{self.ty(kind)} {name} = {value}'

    def finish(self, level, line):
        self.put(level, line + ('' if self.lang == 'go' else ';'))

    def statement(self, level, node):
        match node:
            case ast.AnnAssign(target=ast.Name(id=n), annotation=ast.Name(id=t), value=x):
                self.finish(level, self.decl(n, t, self.expr(x)))
            case ast.Assign(targets=[x], value=y):
                self.finish(level, f'{self.expr(x)} = {self.expr(y)}')
            case ast.AugAssign(target=x, op=op, value=y):
                self.finish(level, f'{self.expr(x)} {self.ops[type(op)]}= {self.expr(y)}')
            case ast.Return(value=x):
                self.finish(level, 'return ' + self.expr(x))
            case ast.Break():
                self.finish(level, 'break')
            case ast.If(test=t, body=body, orelse=other):
                self.put(level, 'if ' + self.expr(t) + ' {')
                self.block(level + 1, body)
                if other:
                    self.put(level, '} else {')
                    self.block(level + 1, other)
                self.put(level, '}')
            case ast.For(target=ast.Name(id=n), iter=ast.Call(func=ast.Name(id='range'), args=args), body=body, orelse=[]):
                low = '0' if len(args) == 1 else self.expr(args[0])
                high = self.expr(args[-1])
                if self.lang == 'rs':
                    line = f'for {n} in {low}..{high} {{'
                elif self.lang == 'go':
                    line = f'for {n} := int64({low}); {n} < {high}; {n}++ {{'
                else:
                    kind = 'int64_t' if self.lang == 'c' else 'let'
                    line = f'for ({kind} {n} = {low}; {n} < {high}; ++{n}) {{'
                self.put(level, line)
                self.block(level + 1, body)
                self.put(level, '}')
            case _:
                raise ValueError(f'unsupported statement: {ast.dump(node)}')

    def block(self, level, body):
        for node in body:
            self.statement(level, node)

    def function(self, node):
        name = node.name
        args = [(a.arg, a.annotation.id) for a in node.args.args]
        result = self.ty(node.returns.id)
        if self.lang == 'c':
            head = f'static inline {result} {name}(' + ', '.join(f'{self.ty(t)} {n}' for n, t in args) + ')'
        elif self.lang == 'rs':
            head = f'fn {name}(' + ', '.join(f'mut {n}: {self.ty(t)}' for n, t in args) + f') -> {result}'
        elif self.lang == 'go':
            head = f'func {name}(' + ', '.join(f'{n} {self.ty(t)}' for n, t in args) + f') {result}'
        else:
            head = f'function {name}(' + ', '.join(n for n, _ in args) + ')'
        self.put(0, head + ' {')
        self.block(1, node.body)
        self.put(0, '}\n')


C_HEAD = '''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <time.h>
typedef struct { double v[81]; } F64;
typedef struct { double v[170000]; } Trace;
#define trace(n) ((Trace){{0.0}})
static inline F64 zeros(int64_t n) { (void)n; return (F64){{0.0}}; }
static inline int64_t mix(int64_t h, double x) {
    return (h * INT64_C(1664525) + (int64_t)(x + 0.3141592653589793)) & INT64_C(4294967295);
}
'''
C_MAIN = '''static double now(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) return 0.0;
    return (double)ts.tv_sec * 1000.0 + (double)ts.tv_nsec / 1e6;
}
int main(void) {
    int64_t (*const runs[])(int64_t) = {orbit_batch, spp_batch, ins_batch};
    const int64_t counts[] = {1000, 2000, 10000};
    for (int i = 0; i < 3; ++i) {
        const double start = now();
        const int64_t h = runs[i](counts[i]);
        printf("%.9f %" PRId64 "\\n", now() - start, h);
    }
    return 0;
}
'''
RS_HEAD = '''#![allow(unused_mut, unused_parens, unused_variables, unused_assignments)]
use std::time::Instant;
type F64 = [f64; 81];
fn zeros(_n: i64) -> F64 { [0.0; 81] }
fn trace(n: i64) -> Vec<f64> { vec![0.0; 17 * n as usize] }
fn packed(v: &[f64]) -> F64 { let mut a = zeros(81); a[..v.len()].copy_from_slice(v); a }
fn abs(x: f64) -> f64 { x.abs() }
fn sin(x: f64) -> f64 { x.sin() }
fn cos(x: f64) -> f64 { x.cos() }
fn sqrt(x: f64) -> f64 { x.sqrt() }
fn cbrt(x: f64) -> f64 { x.cbrt() }
fn atan2(y: f64, x: f64) -> f64 { y.atan2(x) }
fn mix(h: i64, x: f64) -> i64 { (h * 1664525 + (x + 0.3141592653589793) as i64) & 4294967295 }
'''
RS_MAIN = '''fn main() {
    let runs: [fn(i64) -> i64; 3] = [orbit_batch, spp_batch, ins_batch];
    for (fun, n) in runs.iter().zip([1000, 2000, 10000]) {
        let t = Instant::now();
        let h = fun(n);
        println!("{:.9} {}", t.elapsed().as_secs_f64() * 1000.0, h);
    }
}
'''
GO_HEAD = '''package main
import ("fmt"; "math"; "time")
type F64 []float64
func zeros(n int64) F64 { return make(F64, n) }
func trace(n int64) []float64 { return make([]float64, 17*n) }
func mix(h int64, x float64) int64 { return (h*1664525 + int64(x + 0.3141592653589793)) & 4294967295 }
'''
GO_MAIN = '''func main() {
    runs := []func(int64) int64{orbit_batch, spp_batch, ins_batch}
    counts := []int64{1000, 2000, 10000}
    for i, fun := range runs {
        t := time.Now()
        h := fun(counts[i])
        fmt.Printf("%.9f %d\\n", float64(time.Since(t).Nanoseconds())/1e6, h)
    }
}
'''
JS_HEAD = ''''use strict';
function zeros(n) { return new Float64Array(n); }
function trace(n) { return zeros(17 * n); }
function mix(h, x) { return (Math.imul(h, 1664525) + Math.trunc(x + 0.3141592653589793)) >>> 0; }
'''
JS_MAIN = '''const runs = [orbit_batch, spp_batch, ins_batch];
let warm = 0;
for (let i = 0; i < 600; ++i) {
    warm ^= orbit_batch(1) ^ spp_batch(1) ^ ins_batch(10);
}
if (warm !== 0) throw new Error("non-deterministic warmup");
for (const [i, n] of [1000, 2000, 10000].entries()) {
    const t = performance.now();
    const h = runs[i](n);
    console.log(`${(performance.now() - t).toFixed(9)} ${h}`);
}
'''


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('src', type=Path)
    ap.add_argument('out', type=Path)
    args = ap.parse_args()
    base = ast.parse(args.src.read_text())
    for lang, head, tail in (('c', C_HEAD, C_MAIN), ('rs', RS_HEAD, RS_MAIN),
                             ('go', GO_HEAD, GO_MAIN), ('js', JS_HEAD, JS_MAIN)):
        g = Emit(lang)
        for node in base.body:
            if isinstance(node, ast.FunctionDef) and node.name not in ('zeros', 'trace', 'mix', 'main'):
                g.function(node)
        (args.out / f'baseline.{lang}').write_text(head + '\n'.join(g.lines) + '\n' + tail)


if __name__ == '__main__':
    main()
