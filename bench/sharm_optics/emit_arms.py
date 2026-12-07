"""Translate the comparison's deliberately small, typed numeric subset.

Unsupported syntax fails closed. This is not a general Python transpiler.
Invoke with a writable build directory; no emitted sources are checked in.
"""
import ast
from pathlib import Path
import sys


C = '''#define _POSIX_C_SOURCE 200809L
#include <stdbool.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static double *alloc(int64_t n) {
    double *p = calloc((size_t)n, sizeof(double));
    if (!p) abort();
    return p;
}
static int64_t stamp(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts)) abort();
    return (int64_t)ts.tv_sec * INT64_C(1000000000) + ts.tv_nsec;
}
static int64_t mark(int64_t h, int64_t x) {
    return (uint32_t)(((uint32_t)h ^ (uint32_t)x) * UINT32_C(65599));
}
'''
RUST = '''use std::time::Instant;
use std::sync::OnceLock;
static EPOCH: OnceLock<Instant> = OnceLock::new();
fn stamp() -> i64 { EPOCH.get_or_init(Instant::now).elapsed().as_nanos() as i64 }
fn alloc(n: i64) -> Vec<f64> { vec![0.0; n as usize] }
fn mark(h: i64, x: i64) -> i64 { (h as u32 ^ x as u32).wrapping_mul(65599) as i64 }
'''
GO = '''package main
import (
    "fmt"
    "math"
    "time"
)
var epoch = time.Now()
func stamp() int64 { return time.Since(epoch).Nanoseconds() }
func alloc(n int64) []float64 { return make([]float64, n) }
func mark(h, x int64) int64 { return int64((uint32(h) ^ uint32(x)) * 65599) }
'''
JS = '''"use strict";
function stamp() { return Math.floor(performance.now() * 1000000); }
function alloc(n) { return new Float64Array(n); }
function mark(h, x) { return Math.imul(h ^ x, 65599) >>> 0; }
'''

MATH = {'atan2', 'cos', 'floor', 'sin', 'sqrt'}
BINARY = {
    ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.FloorDiv: '/', ast.Mod: '%',
    ast.Eq: '==', ast.NotEq: '!=', ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>=',
}
TYPES = {
    'c': {'float': 'double', 'int': 'int64_t', 'bool': 'bool', 'Array': 'double *', 'None': 'void'},
    'rs': {'float': 'f64', 'int': 'i64', 'bool': 'bool', 'Array': 'Vec<f64>', 'None': '()'},
    'go': {'float': 'float64', 'int': 'int64', 'bool': 'bool', 'Array': '[]float64', 'None': ''},
}


class Emitter:
    def __init__(self, lang, funcs):
        self.lang = lang
        self.funcs = funcs
        self.returns = {f.name: ast.unparse(f.returns) for f in funcs}
        self.returns.update({k: 'float' for k in MATH})
        self.returns.update(alloc='Array', mark='int', clock='int', float='float', int='int')

    def typ(self, expr):
        if isinstance(expr, ast.Constant):
            return type(expr.value).__name__
        if isinstance(expr, ast.Name):
            return self.types[expr.id]
        if isinstance(expr, ast.Subscript):
            assert self.typ(expr.value) == 'Array'
            return 'float'
        if isinstance(expr, ast.UnaryOp) and isinstance(expr.op, ast.USub):
            return self.typ(expr.operand)
        if isinstance(expr, ast.BinOp):
            left, right = self.typ(expr.left), self.typ(expr.right)
            if left != right:
                raise ValueError(f'mixed-width arithmetic: {ast.unparse(expr)}')
            if isinstance(expr.op, ast.Div) and left != 'float':
                raise ValueError(f'unmarked integer division: {ast.unparse(expr)}')
            return left
        if isinstance(expr, ast.Call):
            return self.returns[expr.func.id]
        if isinstance(expr, (ast.Compare, ast.BoolOp)):
            return 'bool'
        raise ValueError(ast.dump(expr))

    def expr(self, x):
        if isinstance(x, ast.Name):
            return x.id
        if isinstance(x, ast.Constant) and isinstance(x.value, (int, float)):
            if isinstance(x.value, bool):
                return str(x.value).lower()
            return repr(x.value)
        if isinstance(x, ast.Subscript):
            node, idx = self.expr(x.value), self.expr(x.slice)
            return f'{node}[({idx}) as usize]' if self.lang == 'rs' else f'{node}[{idx}]'
        if isinstance(x, ast.UnaryOp) and isinstance(x.op, ast.USub):
            return f'(-{self.expr(x.operand)})'
        if isinstance(x, ast.BinOp):
            self.typ(x)
            a, b = self.expr(x.left), self.expr(x.right)
            if self.lang == 'js' and isinstance(x.op, ast.FloorDiv):
                return f'Math.trunc({a} / {b})'
            return f'({a} {BINARY[type(x.op)]} {b})'
        if isinstance(x, ast.Compare) and len(x.ops) == 1:
            return f'({self.expr(x.left)} {BINARY[type(x.ops[0])]} {self.expr(x.comparators[0])})'
        if isinstance(x, ast.BoolOp):
            op = ' && ' if isinstance(x.op, ast.And) else ' || '
            return '(' + op.join(self.expr(v) for v in x.values) + ')'
        if isinstance(x, ast.Call) and not x.keywords:
            name = x.func.id
            args = [self.expr(a) for a in x.args]
            if name in ('float', 'int'):
                arg = args[0]
                if self.lang == 'c':
                    return f'(({TYPES[self.lang][name]})({arg}))'
                if self.lang == 'rs':
                    return f'(({arg}) as {TYPES[self.lang][name]})'
                if self.lang == 'go':
                    return f'{TYPES[self.lang][name]}({arg})'
                return f'Math.trunc({arg})' if name == 'int' else arg
            if name in MATH:
                if self.lang == 'rs':
                    return f'f64::{name}({", ".join(args)})'
                if self.lang == 'go':
                    name = 'math.' + name.capitalize()
                if self.lang == 'js':
                    name = 'Math.' + name
            if name == 'clock':
                name = 'stamp'
            if name == 'drop' and self.lang == 'c':
                name = 'free'
            if name in self.returns and self.lang == 'rs':
                args = [f'&{a}[..]' if self.typ(t) == 'Array' else a for a, t in zip(args, x.args)]
            return name + '(' + ', '.join(args) + ')'
        raise ValueError(ast.dump(x))

    def assign(self, x, kind):
        if isinstance(x, ast.Name):
            old = self.types.setdefault(x.id, kind)
            if old != kind:
                raise ValueError(f'type changed for {x.id}: {old} -> {kind}')
        else:
            assert isinstance(x, ast.Subscript) and kind == 'float'
        return self.expr(x)

    def block(self, statements, indent):
        for x in statements:
            lines = self.statement(x, indent)
            for line in lines:
                yield line

    def statement(self, x, i):
        end = '' if self.lang == 'go' else ';'
        if isinstance(x, ast.Assign) and len(x.targets) == 1:
            name = self.assign(x.targets[0], self.typ(x.value))
            yield f'{i}{name} = {self.expr(x.value)}{end}'
        elif isinstance(x, ast.If):
            cond = self.expr(x.test)
            if cond.startswith('(') and cond.endswith(')'):
                cond = cond[1:-1]
            yield f'{i}if ({cond}) {{' if self.lang in ('c', 'js') else f'{i}if {cond} {{'
            yield from self.block(x.body, i + '    ')
            if x.orelse:
                yield i + '} else {'
                yield from self.block(x.orelse, i + '    ')
            yield i + '}'
        elif isinstance(x, ast.For) and x.iter.func.id == 'range' and not x.orelse:
            arg = [self.expr(a) for a in x.iter.args]
            assert len(arg) in (1, 2) and all(self.typ(a) == 'int' for a in x.iter.args)
            lo, hi = ['0', *arg] if len(arg) == 1 else arg
            name = self.assign(x.target, 'int')
            if self.lang == 'rs':
                # Do not shadow the per-function binding, which can be reassigned in sibling loops.
                yield f'{i}for step_{name} in {lo}..{hi} {{'
                yield f'{i}    {name} = step_{name};'
            elif self.lang == 'go':
                yield f'{i}for {name} = {lo}; {name} < {hi}; {name}++ {{'
            else:
                yield f'{i}for ({name} = {lo}; {name} < {hi}; ++{name}) {{'
            yield from self.block(x.body, i + '    ')
            yield i + '}'
        elif isinstance(x, ast.Return):
            yield f'{i}return {self.expr(x.value)}{end}'
        elif isinstance(x, ast.Break):
            yield f'{i}break{end}'
        elif isinstance(x, ast.Expr) and isinstance(x.value, ast.Call):
            name = x.value.func.id
            if name == 'drop' and self.lang in ('go', 'js'):
                return
            if name == 'print':
                args = ', '.join(self.expr(a) for a in x.value.args)
                if self.lang == 'c':
                    fmt = '"' + ' '.join(['%" PRId64 "'] * len(x.value.args)) + '\\n"'
                    yield f'{i}printf({fmt}, {args});'
                elif self.lang == 'rs':
                    slots = ' '.join(['{}'] * len(x.value.args))
                    yield f'{i}println!("{slots}", {args});'
                else:
                    printer = 'fmt.Println' if self.lang == 'go' else 'console.log'
                    yield f'{i}{printer}({args}){end}'
            else:
                yield i + self.expr(x.value) + end
        else:
            raise ValueError(ast.dump(x))

    def function(self, f):
        params = {a.arg: a.annotation.id for a in f.args.args}
        self.types = dict(params)
        body = list(self.block(f.body, '    '))
        ret = self.returns[f.name]
        def typed(name, kind):
            if self.lang == 'c':
                ty = 'const double *' if kind == 'Array' else TYPES['c'][kind]
                return f'{ty} {name}'
            if self.lang == 'rs':
                ty = '&[f64]' if kind == 'Array' else TYPES['rs'][kind]
                return f'{"mut " if name in ("h",) else ""}{name}: {ty}'
            if self.lang == 'go':
                return f'{name} {TYPES["go"][kind]}'
            return name
        args = ', '.join(typed(n, t) for n, t in params.items())
        if self.lang == 'c':
            header = f'static {TYPES["c"][ret]} {f.name}({args or "void"}) {{'
        elif self.lang == 'rs':
            suffix = '' if ret == 'None' else ' -> ' + TYPES['rs'][ret]
            header = f'fn {f.name}({args}){suffix} {{'
        elif self.lang == 'go':
            header = f'func {f.name}({args}) {TYPES["go"][ret]} {{'
        else:
            header = f'function {f.name}({args}) {{'
        yield header
        for name, kind in self.types.items():
            if name in params:
                continue
            decl = {
                'c': f'{TYPES["c"][kind]} {name};',
                'rs': f'let mut {name}: {TYPES["rs"][kind]};',
                'go': f'var {name} {TYPES["go"][kind]}',
                'js': f'let {name};',
            }[self.lang]
            yield '    ' + decl
        yield from body
        yield '}'

    def render(self):
        prelude, main = {
            'c': (C, 'int main(void) { bench(); return 0; }'),
            'rs': (RUST, 'fn main() { bench(); }'),
            'go': (GO, 'func main() { bench() }'),
            'js': (JS, 'bench();'),
        }[self.lang]
        return prelude + '\n'.join(line for f in self.funcs for line in self.function(f)) + '\n' + main + '\n'


def main(directory):
    source = Path(__file__).with_name('kernels.py').read_text().split('# The translator starts here.', 1)[1]
    # Drop the prose following the marker, then read only the numeric function definitions.
    funcs = [f for f in ast.parse(source.split('\n', 1)[1]).body if isinstance(f, ast.FunctionDef)]
    for lang in ('c', 'rs', 'go', 'js'):
        (directory / f'arm.{lang}').write_text(Emitter(lang, funcs).render())


if __name__ == '__main__':
    main(Path(sys.argv[1]))
