"""Emit native comparison arms from the typed scalar reference, or run it with NumPy storage."""
import ast
import importlib.util
from pathlib import Path
import sys
import time

import baseline

HERE = Path(__file__).resolve().parent
COUNTS = (10_000, 5_000, 200)


def emitter(lang):
    # Reuse the benchmark-only typed AST emitter; no generator is part of the library.
    spec = importlib.util.spec_from_file_location('benchmark_emitter', HERE.parent / 'orbital' / 'emit.py')
    shared = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared)
    shared.BINARY[ast.FloorDiv] = '/'

    class RoboEmitter(shared.Emitter):
        def kind(self, node):
            if isinstance(node, ast.Call) and node.func.id == 'axis_arm':
                return 'int'
            return super().kind(node)

        def expr(self, node):
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.FloorDiv) and self.lang == 'js':
                return f'Math.trunc({self.expr(node.left)} / {self.expr(node.right)})'
            if isinstance(node, ast.Call) and node.func.id == 'cos':
                if self.lang == 'rs':
                    return f'({self.expr(node.args[0])}).cos()'
                return {'c': 'cos', 'go': 'math.Cos', 'js': 'Math.cos'}[self.lang] + f'({self.expr(node.args[0])})'
            return super().expr(node)

    return RoboEmitter(lang)


HEADERS = {
    'c': r'''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static void fail(void) { fputs("robotics benchmark: invalid solve\n", stderr); exit(1); }
static uint64_t now(void) { struct timespec t; if (clock_gettime(CLOCK_MONOTONIC, &t)) fail(); return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec; }
''',
    'rs': '''#![allow(unused_mut, unused_parens, unused_assignments, unused_variables)]
use std::time::Instant;
fn fail() -> ! { panic!("robotics benchmark: invalid solve"); }
''',
    'go': '''package main
import ("fmt"; "math"; "time")
func finite(x float64) bool {return !math.IsInf(x, 0) && !math.IsNaN(x)}
func fail() {panic("robotics benchmark: invalid solve")}
''',
    'js': ''''use strict';
function fail() { throw new Error('robotics benchmark: invalid solve'); }
''',
}


def driver(lang):
    result = {
        'c': ['int main(void) {'],
        'rs': ['fn main() {'],
        'go': ['func main() {'],
        'js': ['for(let pass=0; pass<=2; pass++) {'],
    }[lang]
    for i, n in enumerate(COUNTS):
        if lang == 'js':
            # Two warm process-local rounds; exact full measured work on every arm.
            result.append(f'const n{i} = pass === 2 ? {n} : {max(100, n // 10)};')
        result.extend({
            'c': [f'const uint64_t t{i}=now();', f'const double a{i}=workload{i}({n});', f'const uint64_t d{i}=now()-t{i};'],
            'rs': [f'let t{i}=Instant::now();', f'let a{i}=workload{i}({n});', f'let d{i}=t{i}.elapsed().as_nanos();'],
            'go': [f't{i}:=time.Now();', f'a{i}:=workload{i}({n});', f'd{i}:=time.Since(t{i}).Nanoseconds();'],
            'js': [f'const t{i}=process.hrtime.bigint();', f'const a{i}=workload{i}(n{i});', f'const d{i}=process.hrtime.bigint()-t{i};'],
        }[lang])
    result.extend({
        'c': ['printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRId64 " %" PRId64 " %" PRId64 "\\n", d0,d1,d2,(int64_t)(a0*1e6),(int64_t)(a1*1e6),(int64_t)(a2*1e6));', 'return 0;'],
        'rs': ['println!("{} {} {} {} {} {}", d0,d1,d2,(a0*1e6) as i64,(a1*1e6) as i64,(a2*1e6) as i64);'],
        'go': ['fmt.Println(d0,d1,d2,int64(a0*1e6),int64(a1*1e6),int64(a2*1e6));'],
        'js': ['if(pass===2) console.log([d0,d1,d2,Math.trunc(a0*1e6),Math.trunc(a1*1e6),Math.trunc(a2*1e6)].join(" "));'],
    }[lang])
    return '\n'.join(result + ['}']) + '\n'


def emit(dest):
    nodes = ast.parse((HERE / 'baseline.py').read_text()).body
    funcs = [n for n in nodes if isinstance(n, ast.FunctionDef) and n.name not in ('alloc', 'fail')]
    for lang, header in HEADERS.items():
        e = emitter(lang)
        for func in funcs:
            e.function(func)
        (dest / f'arm.{lang}').write_text(header + '\n'.join(e.lines) + '\n' + driver(lang))


def python_arm():
    times, checks = [], []
    for n, f in zip(COUNTS, (baseline.workload0, baseline.workload1, baseline.workload2)):
        before = time.perf_counter_ns()
        a = f(n)
        times.append(time.perf_counter_ns()-before)
        checks.append(int(a*1e6))
    print(*times, *checks)


if __name__ == '__main__':
    if sys.argv[1] == 'emit':
        emit(Path(sys.argv[2]))
    elif sys.argv[1] == 'python':
        python_arm()
    else:
        raise SystemExit('usage: emit.py [emit DEST | python]')
