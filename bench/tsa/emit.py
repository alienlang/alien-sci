"""Lower the benchmark's deliberately small typed Python subset to native baseline sources.

This is only for keeping the four benchmark ports auditable. There is no
runtime bridge, embedded interpreter, code loading or library dependency.
Unsupported syntax is an error, not a target-specific approximation.
"""
import ast
import sys
from pathlib import Path

OPS = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.FloorDiv: '/', ast.Mod: '%',
       ast.BitAnd: '&', ast.Eq: '==', ast.NotEq: '!=', ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>='}
TYPES = {'c': {'int': 'int64_t', 'float': 'double', 'A': 'Arr'},
         'rs': {'int': 'i64', 'float': 'f64', 'A': 'Vec<f64>'},
         'go': {'int': 'int64', 'float': 'float64', 'A': '[]float64'},
         'js': {}}
MATH = {'exp': 'Exp', 'tanh': 'Tanh', 'log': 'Log', 'log1p': 'Log1p', 'sqrt': 'Sqrt', 'floor': 'Floor',
        'abs': 'Abs', 'min': 'Min', 'max': 'Max'}


class Emitter:
    def __init__(self, target, nodes):
        self.target = target
        self.types = TYPES[target]
        self.signatures = {n.name: ([a.annotation.id for a in n.args.args], n.returns.id) for n in nodes}
        self.signatures.update(buf=(['int'], 'A'), len=(['A'], 'int'), int=(['float'], 'int'), float=(['int'], 'float'))
        self.locals = {}

    def kind(self, n):
        if isinstance(n, ast.Constant):
            return type(n.value).__name__
        if isinstance(n, ast.Name):
            return self.locals[n.id]
        if isinstance(n, ast.Call):
            return self.signatures.get(n.func.id, ([], 'float'))[1]
        if isinstance(n, ast.IfExp):
            return self.kind(n.body)
        if isinstance(n, ast.Subscript):
            return 'float'
        if isinstance(n, ast.UnaryOp):
            return self.kind(n.operand)
        if isinstance(n, ast.BinOp):
            return 'float' if 'float' in (self.kind(n.left), self.kind(n.right)) else 'int'
        raise ValueError(ast.dump(n))

    def expr(self, n, borrowed=False):
        t = self.target
        if isinstance(n, ast.IfExp):
            c = self.expr(n.test)
            a, b = self.expr(n.body, borrowed), self.expr(n.orelse, borrowed)
            if t == 'rs':
                return f'(if {c} {{ {a} }} else {{ {b} }})'
            if t == 'go':
                ty = self.types[self.kind(n)]
                return f'func() {ty} {{ if {c} {{ return {a} }}; return {b} }}()'
            return f'({c} ? {a} : {b})'
        result = self.scalar_expr(n)
        return f'&{result}' if borrowed and t == 'rs' else result

    def scalar_expr(self, n):
        t = self.target
        e = self.expr
        if isinstance(n, ast.Constant) and type(n.value) in (int, float):
            return repr(n.value)
        if isinstance(n, ast.Name):
            return n.id
        if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
            return f'(-{e(n.operand)})'
        if isinstance(n, ast.Subscript):
            x, i = e(n.value), e(n.slice)
            return {'c': f'{x}.v[{i}]', 'rs': f'{x}[({i}) as usize]'}.get(t, f'{x}[{i}]')
        if isinstance(n, ast.BinOp):
            v = f'({e(n.left)} {OPS[type(n.op)]} {e(n.right)})'
            return f'Math.trunc({v})' if t == 'js' and isinstance(n.op, ast.FloorDiv) else v
        if isinstance(n, ast.Compare) and len(n.ops) == 1:
            return f'({e(n.left)} {OPS[type(n.ops[0])]} {e(n.comparators[0])})'
        if isinstance(n, ast.BoolOp):
            return '(' + (' && ' if isinstance(n.op, ast.And) else ' || ').join(e(x) for x in n.values) + ')'
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name) and not n.keywords:
            name = n.func.id
            args = [e(x) for x in n.args]
            if name == 'len':
                arg, = args
                return {'c': f'{arg}.n', 'rs': f'({arg}.len() as i64)', 'go': f'int64(len({arg}))', 'js': f'{arg}.length'}[t]
            if name in ('int', 'float'):
                arg, = args
                if t == 'rs':
                    return f'({arg} as {self.types[name]})'
                if t == 'go':
                    return f'{self.types[name]}({arg})'
                if t == 'c':
                    return f'(({self.types[name]}) {arg})'
                return f'Math.trunc({arg})' if name == 'int' else arg
            if name in MATH:
                if t == 'rs':
                    return f'f64::{name if name != "log" else "ln"}({", ".join(args)})' if name != 'log1p' else f'f64::ln_1p({args[0]})'
                if t == 'go':
                    name = f'math.{MATH[name]}'
                elif t == 'js':
                    name = f'Math.{name}'
                elif name in ('min', 'max', 'abs'):
                    name = 'f' + name
            elif t == 'rs':
                sig, _ = self.signatures[name]
                args = [e(x, kind == 'A') for x, kind in zip(n.args, sig, strict=True)]
            if name == 'lgamma' and t == 'c':
                name = 'kernel_lgamma'
            return f'{name}({", ".join(args)})'
        raise ValueError(ast.dump(n))

    def block(self, nodes, indent=1):
        t = self.target
        p = '    ' * indent
        e = self.expr
        out = []
        for n in nodes:
            if isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name):
                name, kind = n.target.id, n.annotation.id
                self.locals[name] = kind
                ty = self.types.get(kind)
                x = e(n.value)
                code = {'c': f'{ty} {name} = {x};', 'rs': f'let mut {name}: {ty} = {x};',
                        'go': f'var {name} {ty} = {x}', 'js': f'let {name} = {x};'}[t]
            elif isinstance(n, ast.Assign) and len(n.targets) == 1:
                code = f'{e(n.targets[0])} = {e(n.value)}' + ('' if t == 'go' else ';')
            elif isinstance(n, ast.AugAssign):
                code = f'{e(n.target)} {OPS[type(n.op)]}= {e(n.value)}' + ('' if t == 'go' else ';')
            elif isinstance(n, ast.Return):
                code = 'return ' + e(n.value) + ('' if t == 'go' else ';')
            elif isinstance(n, ast.If):
                test = e(n.test)
                if not test.startswith('('):
                    test = f'({test})'
                code = f'if {test} {{\n{self.block(n.body, indent + 1)}\n{p}}}'
                if n.orelse:
                    code += f' else {{\n{self.block(n.orelse, indent + 1)}\n{p}}}'
            elif isinstance(n, ast.For) and not n.orelse and n.iter.func.id == 'range':
                name = n.target.id
                self.locals[name] = 'int'
                args = [e(x) for x in n.iter.args]
                lo, hi = ('0', args[0]) if len(args) == 1 else args
                head = {'c': f'for (int64_t {name} = {lo}; {name} < {hi}; ++{name})',
                        'rs': f'for {name} in ({lo})..({hi})',
                        'go': f'for {name} := int64({lo}); {name} < {hi}; {name}++',
                        'js': f'for (let {name} = {lo}; {name} < {hi}; ++{name})'}[t]
                code = f'{head} {{\n{self.block(n.body, indent + 1)}\n{p}}}'
            else:
                raise ValueError(ast.dump(n))
            out.append(p + code)
        return '\n'.join(out)

    def function(self, n):
        t = self.target
        kinds, ret = self.signatures[n.name]
        self.locals = {a.arg: k for a, k in zip(n.args.args, kinds, strict=True)}
        names = []
        for a, k in self.locals.items():
            ty = self.types.get(k)
            names.append({'c': f'{ty} {a}', 'rs': f'{a}: ' + ('&[f64]' if k == 'A' else str(ty)),
                          'go': f'{a} {ty}', 'js': a}[t])
        ns = ', '.join(names)
        name = 'kernel_lgamma' if t == 'c' and n.name == 'lgamma' else n.name
        rt = self.types.get(ret)
        h = {'c': f'static {rt} {name}({ns})', 'rs': f'fn {name}({ns}) -> {rt}',
             'go': f'func {name}({ns}) {rt}', 'js': f'function {name}({ns})'}[t]
        return f'{h} {{\n{self.block(n.body)}\n}}'


HEAD = {
    'c': '''#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <inttypes.h>
#include <math.h>
#include <time.h>
typedef struct {double *v; int64_t n;} Arr;
static void *arena[65536];
static size_t used;
static Arr buf(int64_t n) {
    if (n < 0 || used >= 65536) abort();
    double *p = calloc(n ? (size_t)n : 1, sizeof(*p));
    if (!p) abort();
    arena[used++] = p;
    return (Arr){p,n};
}
static void cleanup(size_t mark) {while (used > mark) free(arena[--used]);}
''',
    'rs': '''#![allow(unused_mut, unused_variables, unused_parens)]
fn buf(n: i64) -> Vec<f64> { vec![0.0; n as usize] }
''',
    'go': '''package main
import ("fmt"; "math"; "os"; "time"; "encoding/binary")
func buf(n int64) []float64 { return make([]float64, n) }
''',
    'js': ''''use strict';
const fs = require('node:fs');
function buf(n) { return new Float64Array(n); }
'''
}
TAIL = {
    'c': '''static int64_t now(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts)) abort();
    return (int64_t)ts.tv_sec * 1000000000 + ts.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    int64_t mode = !strcmp(argv[1], "arma") ? 0 : !strcmp(argv[1], "gjr") ? 1 : !strcmp(argv[1], "var") ? 2 : -1;
    if (mode < 0) return 2;
    int64_t count = mode == 0 ? 4000 : mode == 1 ? 5000 : 12000;
    FILE *f = fopen(argv[2], "rb");
    if (!f) return 2;
    Arr y = buf(count);
    if (fread(y.v, sizeof(double), (size_t)count, f) != (size_t)count || fgetc(f) != EOF) abort();
    fclose(f);
    int64_t warm = workload(mode, y);
    cleanup(1);
    int64_t t = now(), check = workload(mode, y);
    double ms = (double)(now() - t) / 1000000.0;
    cleanup(0);
    if (check < 0 || check != warm) return 2;
    printf("CHECK %" PRId64 " %.9f\\n", check, ms);
    return 0;
}
''',
    'rs': '''fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = match args[1].as_str() { "arma" => 0, "gjr" => 1, "var" => 2, _ => panic!("workload") };
    let bytes = std::fs::read(&args[2]).unwrap();
    let y: Vec<f64> = bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();
    assert_eq!(bytes.len(), 8 * [4000, 5000, 12000][mode as usize]);
    let warm = workload(mode, &y);
    let t = std::time::Instant::now();
    let check = workload(mode, &y);
    let ms = t.elapsed().as_secs_f64() * 1000.0;
    assert!(check >= 0 && check == warm);
    println!("CHECK {} {:.9}", check, ms);
}
''',
    'go': '''func main() {
    mode, ok := map[string]int64{"arma": 0, "gjr": 1, "var": 2}[os.Args[1]]
    if !ok { panic("workload") }
    raw, err := os.ReadFile(os.Args[2]); if err != nil { panic(err) }
    n := []int{4000, 5000, 12000}[mode]
    if len(raw) != 8*n { panic("fixture size") }
    y := make([]float64, n)
    for i := range y { y[i] = math.Float64frombits(binary.LittleEndian.Uint64(raw[i*8:])) }
    warm := workload(mode, y)
    t := time.Now()
    check := workload(mode, y)
    ms := float64(time.Since(t).Nanoseconds()) / 1e6
    if check < 0 || check != warm { panic("workload failed or changed after warmup") }
    fmt.Printf("CHECK %d %.9f\\n", check, ms)
}
''',
    'js': '''const mode = ['arma', 'gjr', 'var'].indexOf(process.argv[2]);
if (mode < 0) throw new Error('workload');
const bytes = fs.readFileSync(process.argv[3]);
if (bytes.length !== 8 * [4000,5000,12000][mode]) throw new Error('fixture size');
const y = new Float64Array(bytes.buffer, bytes.byteOffset, bytes.length / 8);
let warm = 0;
for (let i = 0; i < 5; ++i) warm = workload(mode, y);
const t = process.hrtime.bigint();
const check = workload(mode, y);
const ms = Number(process.hrtime.bigint() - t) / 1e6;
if (check < 0 || check !== warm) throw new Error('workload failed or changed after warmup');
console.log(`CHECK ${check} ${ms.toFixed(9)}`);
'''
}


def main():
    target, directory = sys.argv[1:]
    source = Path(__file__).with_name('baseline.py').read_text()
    block = source.split('# BEGIN KERNELS\n', 1)[1].split('# END KERNELS', 1)[0]
    nodes = ast.parse(block).body
    emitter = Emitter(target, nodes)
    result = '\n'.join([HEAD[target], *(emitter.function(n) for n in nodes), TAIL[target]])
    (Path(directory) / f'baseline.{target}').write_text(result)


if __name__ == '__main__':
    main()
