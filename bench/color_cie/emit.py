"""Emit the native comparison arms and one independent little-endian fixture."""
import ast
import pathlib
import re
import sys
from time import perf_counter_ns

import numpy as np

import kernels

ROOT = pathlib.Path(__file__).resolve().parents[2]
N = (500000, 200000, 50000)
LAND = (0, 1500000, 3000000, 3600000, 3700000)
OPS = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Div: '/', ast.Lt: '<', ast.Gt: '>',
       ast.LtE: '<=', ast.GtE: '>=', ast.Eq: '==', ast.NotEq: '!='}


def tab(name):
    source = (ROOT / 'lib/color_spectral.aln').read_text()
    body = re.search(r'\(def- ' + name + r' \(\)[^\n]*\n\s*\(pack-(?:f64|words)\s+([^)]+)\)', source)
    return [float(x) for x in body.group(1).split()]


def fixture(path):
    rng = np.random.default_rng(24301)
    rgb = rng.uniform(0.001, 0.999, size=(N[0] * 2, 3))
    xyz = rng.uniform(0.0001, 1, size=(N[1], 3)) @ np.array([
        [0.4123907992659594, 0.2126390058715103, 0.019330818715591825],
        [0.35758433938387796, 0.7151686787677559, 0.11919477979462596],
        [0.1804807884018343, 0.07219231536073371, 0.9505321522496607],
    ])
    weights = np.asarray(tab('planck-weights')).reshape(-1, 4)
    m = (1e6 / rng.uniform(1600, 24000, size=N[2])).reshape(-1, 1)
    e = weights[:, 3]
    w = 1.0 / np.expm1(m * e)
    v = w @ weights[:, :3]
    dv = (-w * e * (1.0 + w)) @ weights[:, :3]
    uv = v[:, :2] / v[:, 2:]
    duv = (dv[:, :2] - uv * dv[:, 2:]) / v[:, 2:]
    perp = duv[:, [1, 0]] * [-1.0, 1.0]
    perp /= np.sqrt(np.sum(perp * perp, axis=1, keepdims=True))
    uv += perp * rng.uniform(-0.02, 0.02, size=(N[2], 1))
    with path.open('wb') as f:
        for val in (rgb, xyz, uv):
            val.astype('<f8').tofile(f)


class Emitter:
    """Only implements the numeric syntax used in kernels.py; unsupported nodes fail closed."""
    def __init__(self, lang):
        self.lang = lang
        self.types = {}

    def ty(self, typ):
        return {'c': {'float': 'double', 'int': 'int'}, 'rs': {'float': 'f64', 'int': 'usize'},
                'go': {'float': 'float64', 'int': 'int'}, 'js': {}}[self.lang].get(typ, typ)

    def expr(self, node, typ=None):
        if isinstance(node, ast.Constant):
            return repr(node.value)
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.BinOp):
            return f'({self.expr(node.left)} {OPS[type(node.op)]} {self.expr(node.right)})'
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return f'(-{self.expr(node.operand)})'
        if isinstance(node, ast.Compare) and len(node.ops) == 1:
            return f'({self.expr(node.left)} {OPS[type(node.ops[0])]} {self.expr(node.comparators[0])})'
        if isinstance(node, ast.BoolOp):
            op = ' && ' if isinstance(node.op, ast.And) else ' || '
            return '(' + op.join(self.expr(v) for v in node.values) + ')'
        if isinstance(node, ast.Subscript):
            name = node.value.id
            suffix = '.v' if self.lang == 'c' and self.types.get(name, '').startswith('T') else ''
            return f'{name}{suffix}[{self.expr(node.slice)}]'
        if isinstance(node, ast.Tuple) and typ and typ.startswith('T'):
            val = ', '.join(self.expr(v) for v in node.elts)
            return {'c': f'({typ}){{{{{val}}}}}', 'rs': f'[{val}]', 'go': f'{typ}{{{val}}}', 'js': f'[{val}]'}[self.lang]
        if isinstance(node, ast.Call):
            fn = node.func.id
            args = ', '.join(self.expr(x) for x in node.args)
            if fn == 'float':
                return {'c': f'((double)({args}))', 'rs': f'({args} as f64)', 'go': f'float64({args})', 'js': args}[self.lang]
            names = ('abs', 'atan2', 'cos', 'exp', 'log', 'pow', 'sin', 'sqrt')
            if fn in names:
                if self.lang == 'rs':
                    return f'f64::{ {"pow": "powf", "log": "ln"}.get(fn, fn) }({args})'
                if self.lang == 'go':
                    fn = 'math.' + fn.capitalize()
                elif self.lang == 'js':
                    fn = 'Math.' + fn
                elif fn == 'abs':
                    fn = 'fabs'
            return f'{fn}({args})'
        raise ValueError(ast.dump(node))

    def body(self, stmts, depth, out):
        lines = []
        for x in stmts:
            p = '    ' * depth
            if isinstance(x, ast.AnnAssign):
                n = x.target.id
                self.types[n] = x.annotation.id
                t, v = self.ty(x.annotation.id), self.expr(x.value, x.annotation.id)
                code = {'c': f'{t} {n} = {v};', 'rs': f'let mut {n}: {t} = {v};',
                        'go': f'var {n} {t} = {v}', 'js': f'let {n} = {v};'}[self.lang]
                lines.append(p + code)
            elif isinstance(x, ast.Assign) and len(x.targets) == 1:
                n = x.targets[0].id
                lines.append(p + f'{n} = {self.expr(x.value, self.types[n])}' + (';' if self.lang != 'go' else ''))
            elif isinstance(x, ast.Return):
                lines.append(p + f'return {self.expr(x.value, out)}' + (';' if self.lang != 'go' else ''))
            elif isinstance(x, (ast.If, ast.While)):
                predicate = self.expr(x.test)
                if predicate.startswith('('):
                    predicate = predicate[1:-1]
                kind = 'if' if isinstance(x, ast.If) else ('for' if self.lang == 'go' else 'while')
                if self.lang in ('c', 'js'):
                    predicate = f'({predicate})'
                lines.append(p + f'{kind} {predicate} {{')
                lines.extend(self.body(x.body, depth + 1, out))
                if x.orelse:
                    lines.append(p + '} else {')
                    lines.extend(self.body(x.orelse, depth + 1, out))
                lines.append(p + '}')
            else:
                raise ValueError(ast.dump(x))
        return lines

    def function(self, fn):
        self.types = {a.arg: a.annotation.id for a in fn.args.args}
        args = [(name, self.ty(typ)) for name, typ in self.types.items()]
        ret = self.ty(fn.returns.id)
        name = fn.name
        if self.lang == 'c':
            params = ', '.join(f'{t} {n}' for n, t in args) or 'void'
            header = f'static {ret} {name}({params})'
        elif self.lang == 'rs':
            params = ', '.join(f'{n}: {t}' for n, t in args)
            header = f'fn {name}({params}) -> {ret}'
        elif self.lang == 'go':
            params = ', '.join(f'{n} {t}' for n, t in args)
            header = f'func {name}({params}) {ret}'
        else:
            header = f'function {name}({", ".join(self.types)})'
        return '\n'.join([header + ' {', *self.body(fn.body, 1, fn.returns.id), '}'])

    def table(self, k, data):
        spans = [', '.join(repr(x) for x in data[i:i+4]) for i in range(0, len(data), 4)]
        rows = ',\n    '.join(spans) + ','
        if self.lang == 'c':
            return f'static const double {k}[] = {{\n    {rows}\n}};'
        if self.lang == 'rs':
            return f'const {k}: [f64; {len(data)}] = [\n    {rows}\n];'
        if self.lang == 'go':
            return f'var {k} = [...]float64{{\n    {rows}\n}}'
        return f'const {k} = new Float64Array([\n    {rows}\n]);'


PRELUDE = {
    'c': '''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
typedef struct { double v[2]; } T2;
typedef struct { double v[3]; } T3;
typedef struct { double v[6]; } T6;
typedef struct { double v[8]; } T8;''',
    'rs': '''#![allow(unused_mut, unused_parens)]
use std::{env, fs, time::Instant};
type T2 = [f64; 2];
type T3 = [f64; 3];
type T6 = [f64; 6];
type T8 = [f64; 8];''',
    'go': '''package main
import ("encoding/binary"; "math"; "fmt"; "os"; "time")
type T2 [2]float64
type T3 [3]float64
type T6 [6]float64
type T8 [8]float64''',
    'js': "'use strict';\nconst fs = require('node:fs');\nconst {performance} = require('node:perf_hooks');",
}


def emit(dst):
    fixture(dst / 'fixture.bin')
    weights, seeds = tab('planck-weights'), tab('locus-grid')
    source = ast.parse(pathlib.Path(kernels.__file__).read_text())
    for lang, prelude in PRELUDE.items():
        e = Emitter(lang)
        code = [e.function(fn) for fn in source.body if isinstance(fn, ast.FunctionDef)]
        driver = pathlib.Path(__file__).with_name('drivers.' + lang).read_text()
        (dst / ('arm.' + lang)).write_text('\n\n'.join([
            prelude, e.table('WEIGHTS', weights), e.table('SEEDS', seeds), *code, driver]))


def hash_lane(h, value, scale):
    q = int(abs(value) * scale + 0.5)
    return ((h ^ ((-q if value < 0.0 else q) & 0xffffffff)) * 16777619) & 0xffffffff


def python_arm(path):
    kernels.WEIGHTS, kernels.SEEDS = tab('planck-weights'), tab('locus-grid')
    fixture_data = np.fromfile(path, dtype='<f8')
    if fixture_data.size != LAND[4]:
        raise ValueError('wrong fixture shape')
    a, b, xyz, uv = (fixture_data[lo:hi].tolist() for lo, hi in zip(LAND[:-1], LAND[1:]))
    t = perf_counter_ns()
    lab1 = [kernels.rgb_lab(a[i], a[i+1], a[i+2]) for i in range(0, len(a), 3)]
    lab2 = [kernels.rgb_lab(b[i], b[i+1], b[i+2]) for i in range(0, len(b), 3)]
    de = np.fromiter((kernels.de(x, y) for x, y in zip(lab1, lab2)), dtype=np.float64, count=N[0])
    t1 = perf_counter_ns()
    ctx = kernels.context()
    ucs = [kernels.xyz_ucs(xyz[i], xyz[i+1], xyz[i+2], ctx) for i in range(0, len(xyz), 3)]
    back = np.asarray([kernels.ucs_xyz(x, ctx) for x in ucs])
    t2 = perf_counter_ns()
    cct = np.asarray([kernels.cct(uv[i], uv[i+1]) for i in range(0, len(uv), 2)])
    t3 = perf_counter_ns()
    hs = []
    for values, scales in ((de, (16384.0,)), (ucs, (4096.0,) * 3), (back, (1048576.0,) * 3),
                           (cct, (128.0, 1048576.0))):
        flat = np.ravel(values).tolist()
        h = 2166136261
        for i, x in enumerate(flat):
            h = hash_lane(h, x, scales[i % len(scales)])
        hs.append(h)
    print(t1 - t, t2 - t1, t3 - t2, *hs)


if __name__ == '__main__':
    if len(sys.argv) != 3 or sys.argv[1] not in ('emit', 'python'):
        raise SystemExit('usage: emit.py (emit|python) path')
    if sys.argv[1] == 'emit':
        emit(pathlib.Path(sys.argv[2]))
    else:
        python_arm(pathlib.Path(sys.argv[2]))
