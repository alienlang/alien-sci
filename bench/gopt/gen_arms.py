"""Regenerate the four non-Python reference arms from the typed scalar baseline.

Run `python3 bench/gopt/gen_arms.py <scratch-dir>`. Only the reference source subset used by
baseline.py is accepted. Platform-native clocks and SplitMix64 are emitted in
each target's prelude, with no cross-language calls during measurement.
"""
import ast
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXTERNAL = {
    'unit': ('F', ['U']), 'below': ('I', ['U', 'I']),
    'float': ('F', ['I']), 'int': ('I', ['F']),
    'sqrt': ('F', ['F']), 'log': ('F', ['F']), 'exp': ('F', ['F']),
    'sin': ('F', ['F']), 'cos': ('F', ['F']),
}
C_TYPES = {'F': 'double', 'I': 'int64_t', 'A': 'const double *', 'M': 'double *',
           'B': 'const int64_t *', 'N': 'int64_t *', 'U': 'uint64_t *', 'None': 'void'}
GO_TYPES = {'F': 'float64', 'I': 'int64', 'A': '[]float64', 'M': '[]float64',
            'B': '[]int64', 'N': '[]int64', 'U': '*uint64', 'None': ''}
RS_TYPES = {'F': 'f64', 'I': 'i64', 'A': '&[f64]', 'M': '&mut [f64]',
            'B': '&[i64]', 'N': '&mut [i64]', 'U': '&mut u64', 'None': ''}
BINOPS = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.FloorDiv: '/', ast.Mod: '%'}
COMPARE = {ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>=', ast.Eq: '==', ast.NotEq: '!='}
SKIP = {'make_f', 'make_i', 'seed', 'next_word', 'unit', 'below', 'main'}

C_PRE = '''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <time.h>

static inline int64_t imin(int64_t x, int64_t y) { return x < y ? x : y; }
static inline int64_t imax(int64_t x, int64_t y) { return x > y ? x : y; }
static uint64_t next_word(uint64_t *rng) {
    uint64_t z = (*rng += UINT64_C(0x9e3779b97f4a7c15));
    z = (z ^ (z >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94d049bb133111eb);
    return z ^ (z >> 31);
}
static double unit(uint64_t *rng) { return (double)(next_word(rng) >> 11) / 9007199254740992.0; }
static int64_t below(uint64_t *rng, int64_t n) {
    int64_t k = 0;
    for (int i = 0; i < 8; ++i) {
        const int64_t v = (int64_t)(next_word(rng) >> 4);
        k = v % n;
        if (v - k <= (INT64_C(1) << 60) - n) break;
    }
    return k;
}
'''
C_END = '''static int64_t nano(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * INT64_C(1000000000) + ts.tv_nsec;
}
int main(void) {
    const int64_t t0 = nano();
    const double a = cma();
    const int64_t t1 = nano();
    const double b = shade(0), c = shade(1);
    const int64_t t2 = nano();
    const double d = direct();
    const int64_t t3 = nano();
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %.17g %.17g %.17g %.17g\\n",
           t1 - t0, t2 - t1, t3 - t2, a, b, c, d);
    return 0;
}
'''
GO_PRE = '''package main

import (
    "fmt"
    "math"
    "time"
)

func choose[T any](p bool, a, b T) T { if p { return a }; return b }
func next_word(rng *uint64) uint64 {
    *rng += 0x9e3779b97f4a7c15
    z := *rng
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9
    z = (z ^ (z >> 27)) * 0x94d049bb133111eb
    return z ^ (z >> 31)
}
func unit(rng *uint64) float64 { return float64(next_word(rng) >> 11) / 9007199254740992.0 }
func below(rng *uint64, n int64) int64 {
    var k int64
    for i := 0; i < 8; i++ {
        v := int64(next_word(rng) >> 4)
        k = v % n
        if v - k <= (1 << 60) - n { break }
    }
    return k
}
'''
GO_END = '''func main() {
    t0 := time.Now(); a := cma(); t1 := time.Now()
    b, c := shade(0), shade(1); t2 := time.Now()
    d := direct(); t3 := time.Now()
    fmt.Printf("%d %d %d %.17g %.17g %.17g %.17g\\n", t1.Sub(t0).Nanoseconds(), t2.Sub(t1).Nanoseconds(), t3.Sub(t2).Nanoseconds(), a, b, c, d)
}
'''
RS_PRE = '''#![allow(unused_parens, unused_mut, unused_variables, non_snake_case)]

fn next_word(rng: &mut u64) -> u64 {
    *rng = rng.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *rng;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}
fn unit(rng: &mut u64) -> f64 { (next_word(rng) >> 11) as f64 / 9007199254740992.0 }
fn below(rng: &mut u64, n: i64) -> i64 {
    let mut k = 0;
    for _ in 0..8 {
        let v = (next_word(rng) >> 4) as i64;
        k = v % n;
        if v - k <= (1_i64 << 60) - n { break; }
    }
    k
}
'''
RS_END = '''fn main() {
    use std::time::Instant;
    let t0 = Instant::now(); let a = cma(); let t1 = Instant::now();
    let b = shade(0); let c = shade(1); let t2 = Instant::now();
    let d = direct(); let t3 = Instant::now();
    println!("{} {} {} {:.17e} {:.17e} {:.17e} {:.17e}", (t1-t0).as_nanos(), (t2-t1).as_nanos(), (t3-t2).as_nanos(), a, b, c, d);
}
'''
JS_PRE = '''"use strict";

// High 32 bits of a 32-by-32 product from four exact 16-bit products.
function mul_hi(x, y) {
    const xl = x & 0xffff, xh = x >>> 16;
    const yl = y & 0xffff, yh = y >>> 16;
    const mid = (Math.imul(xh, yl) >>> 0) + (Math.imul(xl, yh) >>> 0);
    const low = (Math.imul(xl, yl) >>> 0) + (mid & 0xffff) * 65536;
    return ((Math.imul(xh, yh) >>> 0) + Math.floor(mid / 65536) + Math.floor(low / 4294967296)) >>> 0;
}
function seed_word(word) {
    return {hi: Math.floor(word / 4294967296) >>> 0, lo: word >>> 0, mixHi: 0, mixLo: 0};
}
// Advance and mix the unsigned 64-bit word as two unsigned 32-bit lanes.
function next_word(rng) {
    let lo = (rng.lo + 0x7f4a7c15) >>> 0;
    let hi = (rng.hi + 0x9e3779b9 + (lo < rng.lo ? 1 : 0)) >>> 0;
    rng.lo = lo;
    rng.hi = hi;
    lo ^= (lo >>> 30) | (hi << 2);
    hi ^= hi >>> 30;
    hi = (mul_hi(lo, 0x1ce4e5b9) + Math.imul(hi, 0x1ce4e5b9) + Math.imul(lo, 0xbf58476d)) >>> 0;
    lo = Math.imul(lo, 0x1ce4e5b9) >>> 0;
    lo ^= (lo >>> 27) | (hi << 5);
    hi ^= hi >>> 27;
    hi = (mul_hi(lo, 0x133111eb) + Math.imul(hi, 0x133111eb) + Math.imul(lo, 0x94d049bb)) >>> 0;
    lo = Math.imul(lo, 0x133111eb) >>> 0;
    rng.mixLo = (lo ^ ((lo >>> 31) | (hi << 1))) >>> 0;
    rng.mixHi = (hi ^ (hi >>> 31)) >>> 0;
}
function unit(rng) {
    next_word(rng);
    return (rng.mixHi * 2097152 + (rng.mixLo >>> 11)) / 9007199254740992;
}
function below(rng, n) {
    // Split the top 60 bits at bit 28. The reduced product fits exactly for all benchmark bounds.
    let k = 0;
    for (let i = 0; i < 8; ++i) {
        next_word(rng);
        const hi = rng.mixHi, lo = rng.mixLo >>> 4;
        k = ((hi % n) * 268435456 + lo) % n;
        // Only the top high limb can fall in the final incomplete block.
        if (hi !== 0xffffffff || 268435456 - lo >= n - k) break;
    }
    return k;
}
'''
JS_END = '''for (let warm = 0; warm < 2; ++warm) { cma(); shade(0); shade(1); direct(); }
const t0 = process.hrtime.bigint(), a = cma(), t1 = process.hrtime.bigint();
const b = shade(0), c = shade(1), t2 = process.hrtime.bigint();
const d = direct(), t3 = process.hrtime.bigint();
console.log([t1-t0, t2-t1, t3-t2, a, b, c, d].join(" "));
'''


def annotation(node):
    return 'None' if isinstance(node, ast.Constant) and node.value is None else node.id


class Emitter:
    def __init__(self, lang, functions):
        self.lang = lang
        self.functions = functions
        self.signatures = EXTERNAL | {
            f.name: (annotation(f.returns), [annotation(a.annotation) for a in f.args.args])
            for f in functions
        }
        self.types = {'c': C_TYPES, 'go': GO_TYPES, 'rs': RS_TYPES, 'js': {}}[lang]

    def typename(self, node):
        if isinstance(node, ast.Constant):
            return 'F' if isinstance(node.value, float) else 'I'
        if isinstance(node, ast.Name):
            return self.vars[node.id]
        if isinstance(node, ast.Subscript):
            return 'F' if self.typename(node.value) in ('A', 'M') else 'I'
        if isinstance(node, ast.IfExp):
            return self.typename(node.body)
        if isinstance(node, ast.UnaryOp):
            return self.typename(node.operand)
        if isinstance(node, ast.BinOp):
            return self.typename(node.left)
        if isinstance(node, ast.Call):
            fn = node.func.id
            return self.typename(node.args[0]) if fn in ('min', 'max', 'abs') else self.signatures[fn][0]
        raise NotImplementedError(ast.dump(node))

    def value(self, node):
        k = self.lang
        v = self.value
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Constant):
            if k == 'rs' and isinstance(node.value, float):
                return f'{node.value!r}_f64'
            return repr(node.value)
        if isinstance(node, ast.Subscript):
            idx = v(node.slice)
            if k == 'rs':
                idx = f'({idx}) as usize'
            return f'{v(node.value)}[{idx}]'
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return f'(-{v(node.operand)})'
        if isinstance(node, ast.BoolOp):
            op = ' && ' if isinstance(node.op, ast.And) else ' || '
            return '(' + op.join(v(a) for a in node.values) + ')'
        if isinstance(node, ast.Compare) and len(node.ops) == 1:
            op = COMPARE[type(node.ops[0])]
            if k == 'js' and op in ('==', '!='):
                op += '='
            return f'({v(node.left)} {op} {v(node.comparators[0])})'
        if isinstance(node, ast.BinOp):
            expr = f'({v(node.left)} {BINOPS[type(node.op)]} {v(node.right)})'
            return f'Math.trunc({expr})' if k == 'js' and isinstance(node.op, ast.FloorDiv) else expr
        if isinstance(node, ast.IfExp):
            p, a, b = (v(node.test), v(node.body), v(node.orelse))
            if k == 'go':
                return f'choose[{self.types[self.typename(node.body)]}]({p}, {a}, {b})'
            if k == 'rs':
                return f'(if {p} {{ {a} }} else {{ {b} }})'
            return f'({p} ? {a} : {b})'
        if isinstance(node, ast.Call):
            fn = node.func.id
            args = [v(a) for a in node.args]
            if fn in ('float', 'int'):
                to = self.signatures[fn][0]
                if k == 'js':
                    return args[0] if fn == 'float' else f'Math.trunc({args[0]})'
                if k == 'c':
                    return f'(({self.types[to]})({args[0]}))'
                if k == 'rs':
                    return f'(({args[0]}) as {self.types[to]})'
                return f'{self.types[to]}({args[0]})'
            if fn in ('min', 'max', 'abs', 'sqrt', 'log', 'exp', 'sin', 'cos'):
                if k == 'js':
                    return f'Math.{fn}({", ".join(args)})'
                if k == 'rs':
                    return f'({args[0]}).{("ln" if fn == "log" else fn)}({", ".join(args[1:])})'
                if k == 'go' and fn not in ('max', 'min'):
                    fn = 'math.' + fn.title()
                if k == 'c' and fn in ('abs', 'min', 'max'):
                    fn = ('f' if self.typename(node.args[0]) == 'F' else 'i') + fn
                return f'{fn}({", ".join(args)})'
            for i, typ in enumerate(self.signatures[fn][1]):
                if not isinstance(node.args[i], ast.Name):
                    continue
                name = node.args[i].id
                if k in ('go', 'rs') and typ == 'U' and name not in self.params:
                    args[i] = ('&mut ' if k == 'rs' else '&') + name
                if k == 'rs' and typ in ('A', 'B', 'M', 'N') and name not in self.params:
                    args[i] = ('&mut ' if typ in ('M', 'N') else '&') + name
            return f'{fn}({", ".join(args)})'
        raise NotImplementedError(ast.dump(node))

    def declare(self, node, indent):
        k, v = self.lang, self.value
        name = node.target.id
        typ = annotation(node.annotation)
        x = node.value
        if typ in ('M', 'N'):
            size = v(x.args[0])
            seed0 = '0.0' if typ == 'M' else '0'
            if k == 'c':
                base = 'double' if typ == 'M' else 'int64_t'
                return [f'{base} {name}[{size}];', f'memset({name}, 0, sizeof {name});']
            if k == 'go':
                return [f'{name} := make({self.types[typ]}, {size})']
            if k == 'rs':
                return [f'let mut {name} = vec![{seed0}; ({size}) as usize];']
            # The only integer lanes used by these fixed problems fit in signed 32 bits.
            cls = 'Float64Array' if typ == 'M' else 'Int32Array'
            return [f'let {name} = new {cls}({size});']
        if typ in ('A', 'B'):
            args = ', '.join(v(e) for e in x.elts)
            if k == 'c':
                return [f'{self.types[typ][:-1]}{name}[] = {{{args}}};']
            if k == 'go':
                return [f'{name} := {self.types[typ]}{{{args}}}']
            return [f'{"let" if k == "rs" else "const"} {name} = [{args}];']
        if typ == 'U':
            start = v(x.args[0])
            if k == 'c':
                return [f'uint64_t {name}[] = {{(uint64_t)({start})}};']
            if k == 'go':
                return [f'{name} := uint64({start})']
            if k == 'rs':
                return [f'let mut {name} = ({start}) as u64;']
            return [f'let {name} = seed_word({start});']
        code = v(x)
        if k == 'go' and isinstance(x, ast.IfExp) and any(isinstance(y, ast.Subscript) for y in ast.walk(x)):
            # Go's regular arguments evaluate eagerly; array alternatives can be out of bounds.
            return [f'var {name} {self.types[typ]}', f'if {v(x.test)} {{',
                    f'    {name} = {v(x.body)}', '} else {', f'    {name} = {v(x.orelse)}', '}']
        if k == 'c':
            return [f'{self.types[typ]} {name} = {code};']
        if k == 'go':
            return [f'var {name} {self.types[typ]} = {code}']
        if k == 'rs':
            return [f'let mut {name}: {self.types[typ]} = {code};']
        return [f'let {name} = {code};']

    def block(self, nodes, level):
        p = '    ' * level
        k, v = self.lang, self.value
        end = '' if k == 'go' else ';'
        lines = []
        for n in nodes:
            body = []
            if isinstance(n, ast.Expr) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
                body = ['// ' + n.value.value]
            elif isinstance(n, ast.AnnAssign):
                body = self.declare(n, p)
            elif isinstance(n, ast.Assign):
                dest = v(n.targets[0])
                rhs = n.value
                if k == 'go' and isinstance(rhs, ast.IfExp) and any(isinstance(y, ast.Subscript) for y in ast.walk(rhs)):
                    body = [f'if {v(rhs.test)} {{', f'    {dest} = {v(rhs.body)}',
                            '} else {', f'    {dest} = {v(rhs.orelse)}', '}']
                else:
                    body = [f'{dest} = {v(rhs)}{end}']
            elif isinstance(n, ast.AugAssign):
                rhs = v(n.value)
                if k == 'go' and isinstance(n.value, ast.IfExp):
                    rhs = f'choose[{self.types[self.typename(n.target)]}]({v(n.value.test)}, {v(n.value.body)}, {v(n.value.orelse)})'
                body = [f'{v(n.target)} {BINOPS[type(n.op)]}= {rhs}{end}']
            elif isinstance(n, ast.Return):
                body = [f'return{(" " + v(n.value)) if n.value else ""}{end}']
            elif isinstance(n, (ast.Break, ast.Continue)):
                body = [type(n).__name__.lower() + end]
            elif isinstance(n, ast.Expr):
                body = [v(n.value) + end]
            elif isinstance(n, ast.If):
                lines += [p + f'if {v(n.test)} {{'] + self.block(n.body, level + 1)
                if n.orelse:
                    lines += [p + '} else {'] + self.block(n.orelse, level + 1)
                body = ['}']
            elif isinstance(n, ast.While):
                kw = 'for' if k == 'go' else 'while'
                lines += [p + f'{kw} {v(n.test)} {{'] + self.block(n.body, level + 1)
                body = ['}']
            elif isinstance(n, ast.For):
                a = n.iter.args
                start, stop, step = ('0', v(a[0]), 1) if len(a) == 1 else (v(a[0]), v(a[1]), -1 if len(a) == 3 and isinstance(a[2], ast.UnaryOp) else 2 if len(a) == 3 else 1)
                i = n.target.id
                op = '<' if step > 0 else '>'
                if k == 'go':
                    hdr = f'for {i} := int64({start}); {i} {op} {stop}; {i} += {step} {{'
                elif k == 'rs':
                    span = f'({start})..({stop})'
                    if step < 0:
                        span = f'(({stop} + 1)..({start} + 1)).rev()'
                    elif step == 2:
                        span = f'({span}).step_by(2)'
                    hdr = f'for {i} in {span} {{'
                else:
                    decl = 'let' if k == 'js' else 'int64_t'
                    hdr = f'for ({decl} {i} = {start}; {i} {op} {stop}; {i} += {step}) {{'
                lines += [p + hdr] + self.block(n.body, level + 1)
                body = ['}']
            else:
                raise NotImplementedError(ast.dump(n))
            lines += [p + x for x in body]
        return lines

    def function(self, f):
        self.params = {a.arg: annotation(a.annotation) for a in f.args.args}
        locally = {n.target.id: annotation(n.annotation) for n in ast.walk(f) if isinstance(n, ast.AnnAssign)}
        indices = {n.target.id: 'I' for n in ast.walk(f) if isinstance(n, ast.For)}
        self.vars = self.params | locally | indices
        typ = annotation(f.returns)
        k = self.lang
        if k == 'c':
            a = ', '.join(f'{self.types[t]} {x}' for x, t in self.params.items()) or 'void'
            header = f'static {self.types[typ]} {f.name}({a})'
        elif k == 'go':
            a = ', '.join(f'{x} {self.types[t]}' for x, t in self.params.items())
            header = f'func {f.name}({a}) {self.types[typ]}'.rstrip()
        elif k == 'rs':
            a = ', '.join(f'{x}: {self.types[t]}' for x, t in self.params.items())
            header = f'fn {f.name}({a})' + (f' -> {self.types[typ]}' if typ != 'None' else '')
        else:
            header = f'function {f.name}({", ".join(self.params)})'
        return '\n'.join([header + ' {'] + self.block(f.body, 1) + ['}'])

    def emit(self, pre, suffix):
        return '// Generated by gen_arms.py from baseline.py; edit the shared reference.\n' + pre + '\n' + '\n\n'.join(self.function(f) for f in self.functions) + '\n\n' + suffix


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: gen_arms.py <scratch-dir>')
    out = Path(sys.argv[1])
    tree = ast.parse((ROOT / 'baseline.py').read_text(encoding='utf-8'))
    fns = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name not in SKIP]
    for k, pre, suffix in [('c', C_PRE, C_END), ('go', GO_PRE, GO_END), ('rs', RS_PRE, RS_END), ('js', JS_PRE, JS_END)]:
        (out / ('baseline.' + k)).write_text(Emitter(k, fns).emit(pre, suffix), encoding='utf-8')


if __name__ == '__main__':
    main()
