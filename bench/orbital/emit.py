"""Emit the comparison arms from baseline.py and materialize a single binary fixture.

The emitter only handles the typed numerical subset used by the benchmark; it
is not a general Python compiler. Generated files live in the run's scratch
area. Every arm reads the same little-endian packed binary64 input lanes.
"""

import argparse
import ast
from array import array
import math
from pathlib import Path
import re
import sys
import time

import baseline as b

HERE = Path(__file__).resolve().parent
NK, NL, NP = 200_000, 20_000, 200


_DOP_TABLE = [
    0.05260015195876773,
    0.0197250569845379, 0.0591751709536137,
    0.02958758547680685, 0.0, 0.08876275643042054,
    0.2413651341592667, 0.0, -0.8845494793282861, 0.924834003261792,
    0.037037037037037035, 0.0, 0.0, 0.17082860872947386, 0.12546768756682242,
    0.037109375, 0.0, 0.0, 0.17025221101954405, 0.06021653898045596, -0.017578125,
    0.03709200011850479, 0.0, 0.0, 0.17038392571223998, 0.10726203044637328, -0.015319437748624402, 0.008273789163814023,
    0.6241109587160757, 0.0, 0.0, -3.3608926294469414, -0.868219346841726, 27.59209969944671, 20.154067550477894, -43.48988418106996,
    0.47766253643826434, 0.0, 0.0, -2.4881146199716677, -0.590290826836843, 21.230051448181193, 15.279233632882423, -33.28821096898486, -0.020331201708508627,
    -0.9371424300859873, 0.0, 0.0, 5.186372428844064, 1.0914373489967295, -8.149787010746927, -18.52006565999696, 22.739487099350505, 2.4936055526796523, -3.0467644718982196,
    2.273310147516538, 0.0, 0.0, -10.53449546673725, -2.0008720582248625, -17.9589318631188, 27.94888452941996, -2.8589982771350235, -8.87285693353063, 12.360567175794303, 0.6433927460157636,
    0.054293734116568765, 0.0, 0.0, 0.0, 0.0, 4.450312892752409, 1.8915178993145003, -5.801203960010585, 0.3111643669578199, -0.1521609496625161, 0.20136540080403034, 0.04471061572777259,
    0.01312004499419488, 0.0, 0.0, 0.0, 0.0, -1.2251564463762044, -0.4957589496572502, 1.6643771824549864, -0.35032884874997366, 0.3341791187130175, 0.08192320648511571, -0.022355307863886294,
    -0.18980075407240762, 0.0, 0.0, 0.0, 0.0, 4.450312892752409, 1.8915178993145003, -5.801203960010585, -0.4226823213237919, -0.1521609496625161, 0.20136540080403034, 0.02265179219836082,
]
_SYM_TABLE = [
    1.04242620869991, 1.82020630970714, 0.157739928123617, 2.44002732616735,
    -0.00716989419708120, -2.44699182370524, -1.61582374150097, -1.780828626589451,
]


def tables():
    source = (HERE / '../../lib/orbit_prop.aln').read_text()
    out = []
    for name, size, fallback in [('dop-table', 102, _DOP_TABLE), ('sym-table', 8, _SYM_TABLE)]:
        found = re.search(r'\(def- ' + name + r' \(\) -> f64-vec\s*\(table\s+([^()]*)\)\)', source)
        xs = [float(x) for x in found[1].split()] if found else list(fallback)
        if len(xs) != size:
            raise ValueError(f'{name} expected {size} coefficients')
        out.append(xs)
    return out


def fixture(path):
    if sys.byteorder != 'little':
        raise ValueError('the benchmark targets little-endian machines')
    states, kt, rows, rev, sats, st = (array('d') for _ in range(6))
    es = [0.0, 0.74, 0.999, 0.999999, 1.0, 1.000001, 3.5]
    for i in range(NK):
        e = es[i % len(es)]
        # Exact circular/periapsis inputs plus nonzero radial motion in the general case.
        rho = 0.875 + (i % 113) / 512.0
        v = math.sqrt((1.0 + e) / rho)
        tilt = ((i * 97) % 997) / 1024.0
        vr = 0.0 if i % 11 else -0.0625
        states.extend((rho, 0.0, 0.0, vr, v * math.cos(tilt), v * math.sin(tilt)))
        kt.append((0.125 + (i % 157) / 64.0) * (-1.0 if i % 2 else 1.0))
    for i in range(NL):
        phase = 0.17 + ((i * 127) % 1009) / 180.0
        eq = 1.523679 * math.sin(phase)
        m = i % 2
        t = (18.0 if m else 0.6) + ((i * 239) % 719) / (80.0 if m else 280.0)
        rows.extend((1.0, 0.0, 0.0, 1.523679 * math.cos(phase), eq * 0.9995, eq * 0.031618823507525754, t))
        rev.append(m)
    for i in range(NP):
        rho = 1.15 + (i % 89) / 256.0
        inc = 1.70 + (i % 25) / 2048.0
        v = math.sqrt((1.0 + (i % 13) / 1024.0) / rho)
        sats.extend((rho, 0.0, 0.0, 0.0, v * math.cos(inc), v * math.sin(inc)))
        st.append(62.83185307179586 * (rho * math.sqrt(rho)))
    with path.open('wb') as f:
        for xs in (states, kt, rows, rev, sats, st):
            xs.tofile(f)


TYPES = {
    'c': {'float': 'double', 'int': 'int64_t', 'F': 'const double *', 'W': 'double *', 'None': 'void'},
    'rs': {'float': 'f64', 'int': 'i64', 'F': '&[f64]', 'W': '&mut [f64]', 'None': '()'},
    'go': {'float': 'float64', 'int': 'int', 'F': '[]float64', 'W': '[]float64', 'None': ''},
}
OMIT = {'alloc', 'fail', 'hash32', 'scale2', 'infinite'}
BINARY = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.Mod: '%', ast.BitXor: '^', ast.BitAnd: '&'}
COMPARE = {ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>=', ast.Eq: '==', ast.NotEq: '!='}


class Emitter:
    def __init__(self, lang):
        self.lang = lang
        self.lines = []
        self.level = 0
        self.kinds = {}

    def put(self, line):
        self.lines.append('    ' * self.level + line)

    def kind(self, node):
        if isinstance(node, ast.Constant):
            return type(node.value).__name__
        if isinstance(node, ast.Name):
            return self.kinds[node.id]
        if isinstance(node, ast.Subscript):
            return 'float'
        if isinstance(node, ast.IfExp):
            return self.kind(node.body)
        if isinstance(node, ast.UnaryOp):
            return 'bool' if isinstance(node.op, ast.Not) else self.kind(node.operand)
        if isinstance(node, ast.BinOp):
            return 'float' if 'float' in (self.kind(node.left), self.kind(node.right)) else 'int'
        if isinstance(node, (ast.Compare, ast.BoolOp)):
            return 'bool'
        if isinstance(node, ast.Call):
            return 'int' if node.func.id in ('int', 'hash32') else 'float'
        raise ValueError(f'unknown expression type {ast.dump(node)}')

    def expr(self, node):
        e, lang = self.expr, self.lang
        if isinstance(node, ast.Constant):
            return repr(node.value)
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Subscript):
            idx = e(node.slice)
            return f'{e(node.value)}[({idx}) as usize]' if lang == 'rs' else f'{e(node.value)}[{idx}]'
        if isinstance(node, ast.BinOp):
            return f'({e(node.left)} {BINARY[type(node.op)]} {e(node.right)})'
        if isinstance(node, ast.Compare) and len(node.ops) == 1:
            return f'({e(node.left)} {COMPARE[type(node.ops[0])]} {e(node.comparators[0])})'
        if isinstance(node, ast.UnaryOp):
            return f'({"!" if isinstance(node.op, ast.Not) else "-"}{e(node.operand)})'
        if isinstance(node, ast.BoolOp):
            sep = ' && ' if isinstance(node.op, ast.And) else ' || '
            return '(' + sep.join(map(e, node.values)) + ')'
        if isinstance(node, ast.IfExp):
            cond, a, b0 = e(node.test), e(node.body), e(node.orelse)
            if lang == 'rs':
                return f'(if {cond} {{ {a} }} else {{ {b0} }})'
            if lang == 'go':
                ty = TYPES[lang].get(self.kind(node), 'bool')
                return f'func() {ty} {{ if {cond} {{ return {a} }}; return {b0} }}()'
            return f'({cond} ? {a} : {b0})'
        if isinstance(node, ast.Call):
            name = node.func.id
            args = list(map(e, node.args))
            if name in ('int', 'float'):
                if lang == 'js':
                    return f'Math.trunc({args[0]})' if name == 'int' else args[0]
                ty = TYPES[lang][name]
                return {'c': f'(({ty})({args[0]}))', 'rs': f'(({args[0]}) as {ty})', 'go': f'{ty}({args[0]})'}[lang]
            math_fn = {'abs', 'sin', 'sqrt', 'exp', 'pow', 'log', 'atan2', 'asinh', 'isfinite'}
            if name in math_fn:
                if lang == 'c':
                    name = 'fabs' if name == 'abs' else name
                elif lang == 'rs':
                    method = {'pow': 'powf', 'log': 'ln', 'isfinite': 'is_finite'}.get(name, name)
                    return f'({args[0]}).{method}({", ".join(args[1:])})'
                elif lang == 'go':
                    name = 'finite' if name == 'isfinite' else 'math.' + name.capitalize()
                else:
                    name = 'Number.isFinite' if name == 'isfinite' else 'Math.' + name
            return f'{name}({", ".join(args)})'
        raise ValueError(f'unknown expression {ast.dump(node)}')

    def block(self, xs):
        self.level += 1
        for x in xs:
            self.statement(x)
        self.level -= 1

    def statement(self, node):
        e, lang = self.expr, self.lang
        if isinstance(node, ast.AnnAssign):
            name, kind = node.target.id, node.annotation.id
            self.kinds[name] = kind
            if kind == 'W':
                assert node.value.func.id == 'alloc'
                n = e(node.value.args[0])
                if lang == 'c':
                    self.put(f'double {name}[{n}] = {{0}};')
                elif lang == 'rs':
                    self.put(f'let mut {name}_buf = [0.0_f64; {n}]; let {name} = &mut {name}_buf[..];')
                elif lang == 'go':
                    self.put(f'{name} := make([]float64, {n});')
                else:
                    self.put(f'const {name} = new Float64Array({n});')
            else:
                v = e(node.value)
                if lang == 'go':
                    self.put(f'var {name} {TYPES[lang][kind]} = {v};')
                elif lang == 'rs':
                    self.put(f'let mut {name}: {TYPES[lang][kind]} = {v};')
                elif lang == 'c':
                    self.put(f'{TYPES[lang][kind]} {name} = {v};')
                else:
                    self.put(f'let {name} = {v};')
        elif isinstance(node, ast.Assign) and len(node.targets) == 1:
            self.put(f'{e(node.targets[0])} = {e(node.value)};')
        elif isinstance(node, ast.AugAssign):
            self.put(f'{e(node.target)} {BINARY[type(node.op)]}= {e(node.value)};')
        elif isinstance(node, ast.Expr):
            self.put(e(node.value) + ';')
        elif isinstance(node, ast.Return):
            self.put('return' + ('' if node.value is None else ' ' + e(node.value)) + ';')
        elif isinstance(node, ast.Break):
            self.put('break;')
        elif isinstance(node, (ast.If, ast.While)):
            kw = 'if' if isinstance(node, ast.If) else 'while'
            cond = e(node.test)
            if lang == 'go':
                kw = 'for' if kw == 'while' else kw
            if lang in ('c', 'js') and not isinstance(node.test, (ast.Compare, ast.BoolOp, ast.UnaryOp, ast.IfExp)):
                cond = '(' + cond + ')'
            self.put(f'{kw} {cond} {{')
            self.block(node.body)
            if node.orelse:
                self.put('} else {')
                self.block(node.orelse)
            self.put('}')
        elif isinstance(node, ast.For):
            assert node.iter.func.id == 'range' and not node.orelse
            name = node.target.id
            self.kinds[name] = 'int'
            xs = list(map(e, node.iter.args))
            lo, hi = ('0', xs[0]) if len(xs) == 1 else xs
            if lang == 'rs':
                self.put(f'for {name} in ({lo})..({hi}) {{')
            elif lang == 'go':
                self.put(f'for {name} := {lo}; {name} < {hi}; {name}++ {{')
            else:
                ty = 'int64_t' if lang == 'c' else 'let'
                self.put(f'for ({ty} {name} = {lo}; {name} < {hi}; ++{name}) {{')
            self.block(node.body)
            self.put('}')
        else:
            raise ValueError(f'unknown statement {ast.dump(node)}')

    def function(self, node):
        self.kinds = {x.arg: x.annotation.id for x in node.args.args}
        lang, name, args = self.lang, node.name, self.kinds.items()
        ty = TYPES.get(lang, {})
        returns = 'None' if isinstance(node.returns, ast.Constant) and node.returns.value is None else node.returns.id
        if lang == 'c':
            signature = f'static {ty[returns]} {name}(' + ', '.join(f'{ty[k]} {a}' for a, k in args) + ')'
        elif lang == 'rs':
            signature = f'fn {name}(' + ', '.join(f'{a}: {ty[k]}' for a, k in args) + f') -> {ty[returns]}'
        elif lang == 'go':
            signature = f'func {name}(' + ', '.join(f'{a} {ty[k]}' for a, k in args) + f') {ty[returns]}'
        else:
            signature = f'function {name}(' + ', '.join(self.kinds) + ')'
        self.put(signature + ' {')
        self.block(node.body)
        self.put('}\n')


HEADER = {
    'c': '''#define _POSIX_C_SOURCE 200809L
#include <float.h>
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static double infinite(void) { return INFINITY; }
static double scale2(double x) { return x >= 1 && x < 2 ? 1 : fmax(DBL_MIN, scalbn(1, ilogb(x))); }
static void fail(void) { fputs("orbit benchmark solve failed\\n", stderr); exit(1); }
static int64_t hash32(int64_t h, int64_t q) { return ((uint32_t)h ^ (uint32_t)q) * UINT32_C(16777619); }
''',
    'rs': '''#![allow(unused_mut, unused_assignments, unused_variables, unused_parens)]
use std::io::Read;
use std::time::Instant;
fn infinite() -> f64 { f64::INFINITY }
fn scale2(x: f64) -> f64 { f64::from_bits((x.to_bits() & 0x7ff0000000000000).max(0x0010000000000000)) }
fn fail() -> ! { panic!("orbit benchmark solve failed") }
fn hash32(h: i64, q: i64) -> i64 { ((h as u32) ^ (q as u32)).wrapping_mul(16777619) as i64 }
''',
    'go': '''package main
import ("encoding/binary"; "fmt"; "os"; "math"; "time")
func infinite() float64 { return math.Inf(1) }
func scale2(x float64) float64 {
    bits := math.Float64bits(x) & 0x7ff0000000000000; if bits == 0 { bits = 0x0010000000000000 }; return math.Float64frombits(bits)
}
func fail() { panic("orbit benchmark solve failed") }
func hash32(h int, q int) int { return int((uint32(h)^uint32(q))*16777619) }
func finite(x float64) bool { return !math.IsInf(x,0) && !math.IsNaN(x) }
''',
    'js': ''''use strict';
const fs = require('node:fs');
function infinite() { return Infinity; }
const scaleBuf = new DataView(new ArrayBuffer(8));
function scale2(x) {
    if (x >= 1 && x < 2) return 1;
    scaleBuf.setFloat64(0, x); const e = scaleBuf.getUint32(0) & 0x7ff00000;
    scaleBuf.setUint32(0,e || 0x00100000); scaleBuf.setUint32(4,0); return scaleBuf.getFloat64(0);
}
function fail() { throw new Error('orbit benchmark solve failed'); }
function hash32(h, q) { return Math.imul(h ^ q, 16777619) >>> 0; }
''',
}

DRIVER = {
    'c': '''
static int64_t nanos(void) { struct timespec t; if (clock_gettime(CLOCK_MONOTONIC, &t)) fail(); return t.tv_sec*INT64_C(1000000000)+t.tv_nsec; }
static double *output(size_t n) { double *v = calloc(n, sizeof(double)); if (!v) fail(); return v; }
int main(int argc, char **argv) {
    if (argc != 2) fail();
    double *all = malloc(1561400 * sizeof(double));
    FILE *fp = fopen(argv[1], "rb");
    if (!fp || !all || fread(all, sizeof(double), 1561400, fp) != 1561400 || fgetc(fp) != EOF) fail();
    fclose(fp);
    int64_t t0=nanos(); double *ko=output(1200000); bench_k(all,all+1200000,ko,200000); int64_t t1=nanos();
    double *lo=output(120000); bench_l(all+1400000,all+1540000,lo,20000); int64_t t2=nanos();
    double *od=output(1200); bench_d(DOP,all+1560000,all+1561200,od,200); int64_t t3=nanos();
    double *oy=output(1200); bench_y(SYM,all+1560000,all+1561200,oy,200); int64_t t4=nanos();
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\\n",
           t1-t0,t2-t1,t3-t2,t4-t3,checksum(ko,1200000),checksum(lo,120000),checksum(od,1200),checksum(oy,1200));
    free(oy); free(od); free(lo); free(ko); free(all); return 0;
}
''',
    'rs': '''
fn main() {
    let mut raw = Vec::new();
    std::fs::File::open(std::env::args_os().nth(1).unwrap()).unwrap().read_to_end(&mut raw).unwrap();
    assert_eq!(raw.len(), 1561400*8);
    let all: Vec<f64> = raw.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect();
    let t0=Instant::now(); let mut ko = vec![0.0; 1200000]; bench_k(&all[..1200000],&all[1200000..1400000],&mut ko,200000); let t1=Instant::now();
    let mut lo = vec![0.0; 120000]; bench_l(&all[1400000..1540000],&all[1540000..1560000],&mut lo,20000); let t2=Instant::now();
    let mut od = [0.0;1200]; bench_d(&DOP,&all[1560000..1561200],&all[1561200..],&mut od,200); let t3=Instant::now();
    let mut oy = [0.0;1200]; bench_y(&SYM,&all[1560000..1561200],&all[1561200..],&mut oy,200); let t4=Instant::now();
    println!("{} {} {} {} {} {} {} {}", (t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),(t4-t3).as_nanos(),
        checksum(&ko,1200000),checksum(&lo,120000),checksum(&od,1200),checksum(&oy,1200));
}
''',
    'go': '''
func main() {
    f,e := os.Open(os.Args[1]); if e!=nil { panic(e) }; defer f.Close()
    all := make([]float64,1561400); if e := binary.Read(f,binary.LittleEndian,all); e!=nil { panic(e) }
    t0:=time.Now(); ko:=make([]float64,1200000); bench_k(all[:1200000],all[1200000:1400000],ko,200000); t1:=time.Now()
    lo:=make([]float64,120000); bench_l(all[1400000:1540000],all[1540000:1560000],lo,20000); t2:=time.Now()
    od:=make([]float64,1200); bench_d(DOP,all[1560000:1561200],all[1561200:],od,200); t3:=time.Now()
    oy:=make([]float64,1200); bench_y(SYM,all[1560000:1561200],all[1561200:],oy,200); t4:=time.Now()
    fmt.Println(t1.Sub(t0).Nanoseconds(),t2.Sub(t1).Nanoseconds(),t3.Sub(t2).Nanoseconds(),t4.Sub(t3).Nanoseconds(),
        checksum(ko,1200000),checksum(lo,120000),checksum(od,1200),checksum(oy,1200))
}
''',
    'js': '''
const raw = fs.readFileSync(process.argv[2]);
if (raw.length !== 1561400*8) fail();
const all = new Float64Array(raw.buffer,raw.byteOffset,1561400);
const ks=all.subarray(0,1200000), kt=all.subarray(1200000,1400000), rows=all.subarray(1400000,1540000),
      rev=all.subarray(1540000,1560000), sat=all.subarray(1560000,1561200), dt=all.subarray(1561200);
const wk=new Float64Array(3072), wl=new Float64Array(1536), wp=new Float64Array(12);
for (let i=0;i<3;++i) { bench_k(ks,kt,wk,512); bench_l(rows,rev,wl,256); bench_d(DOP,sat,dt,wp,2); bench_y(SYM,sat,dt,wp,2); }
const now=process.hrtime.bigint;
const t0=now(); const ko=new Float64Array(1200000); bench_k(ks,kt,ko,200000); const t1=now();
const lo=new Float64Array(120000); bench_l(rows,rev,lo,20000); const t2=now();
const od=new Float64Array(1200); bench_d(DOP,sat,dt,od,200); const t3=now();
const oy=new Float64Array(1200); bench_y(SYM,sat,dt,oy,200); const t4=now();
console.log([t1-t0,t2-t1,t3-t2,t4-t3,checksum(ko,1200000),checksum(lo,120000),checksum(od,1200),checksum(oy,1200)].join(' '));
''',
}


def declarations(lang, dop, sym):
    lines = []
    for name, xs in [('DOP', dop), ('SYM', sym)]:
        v = ', '.join(map(repr, xs))
        lines.append({
            'c': f'static const double {name}[] = {{{v}}};',
            'rs': f'const {name}: [f64; {len(xs)}] = [{v}];',
            'go': f'var {name} = []float64{{{v}}}',
            'js': f'const {name} = new Float64Array([{v}]);',
        }[lang])
    return '\n'.join(lines) + '\n'


def emit(dest):
    code = ast.parse((HERE / 'baseline.py').read_text())
    dop, sym = tables()
    for lang in HEADER:
        e = Emitter(lang)
        for n in code.body:
            if isinstance(n, ast.FunctionDef) and n.name not in OMIT:
                e.function(n)
        (dest / f'arm.{lang}').write_text(HEADER[lang] + declarations(lang, dop, sym) + '\n'.join(e.lines) + DRIVER[lang])
    fixture(dest / 'fixture.bin')


def python_arm(path):
    import numpy as np
    dop, sym = (array('d', xs) for xs in tables())
    buf = np.fromfile(path, dtype='<f8')
    if len(buf) != 1561400:
        raise ValueError('incorrect fixture length')
    allv = memoryview(buf)
    ks, kt = allv[:1200000], allv[1200000:1400000]
    rows, rev = allv[1400000:1540000], allv[1540000:1560000]
    sat, dt = allv[1560000:1561200], allv[1561200:]
    t0 = time.perf_counter_ns()
    ko = b.alloc(1200000)
    b.bench_k(ks, kt, ko, NK)
    t1 = time.perf_counter_ns()
    lo = b.alloc(120000)
    b.bench_l(rows, rev, lo, NL)
    t2 = time.perf_counter_ns()
    od = b.alloc(1200)
    b.bench_d(dop, sat, dt, od, NP)
    t3 = time.perf_counter_ns()
    oy = b.alloc(1200)
    b.bench_y(sym, sat, dt, oy, NP)
    t4 = time.perf_counter_ns()
    print(t1-t0, t2-t1, t3-t2, t4-t3, *(b.checksum(v, len(v)) for v in (ko, lo, od, oy)))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument('mode', choices=('emit', 'python'))
    parser.add_argument('path', type=Path)
    cli = parser.parse_args()
    (emit if cli.mode == 'emit' else python_arm)(cli.path)
