"""Emit four comparison arms and run the NumPy-backed scalar reference.

All arms consume the same little-endian binary64 fixture. The numerical loops
live in baseline.py; only storage, compilation, and clocks differ here.
"""
import ast
from array import array
import importlib.util
import math
from pathlib import Path
import random
import sys
import time

import baseline as b

HERE = Path(__file__).resolve().parent
N, NQ, NI, NN = 50000, 10000, 4096, 10000
WIDTHS = [3*N, 3*NQ, 3*NI, 3*NI, 3*NI, 3*NN]
TOTAL = sum(WIDTHS)


def mesh(side):
    """Nondimensional curved height field with analytic normals."""
    for j in range(side):
        for i in range(side):
            x, y = (i-side//2)/64.0, (j-side//2)/64.0
            z = (x*x/4.0+3.0*y*y/8.0)+x*y/8.0
            zx, zy = x/2.0+y/8.0, 3.0*y/4.0+x/8.0
            w = math.sqrt((zx*zx+zy*zy)+1.0)
            yield (x, y, z), (-zx/w, -zy/w, 1.0/w)


def fixture(path):
    rng = random.Random(615107)
    p = array('d', (rng.randrange(-65536, 65536)/4096.0 for _ in range(3*(N+NQ))))
    src, dst, normals, surf = (array('d') for _ in range(4))
    c, s = 0.9659258262890683, 0.25881904510252074
    for j, ((x,y,z), (nx,ny,nz)) in enumerate(mesh(64)):
        src.extend((x, y, z+0.65 if j%17 == 0 else z))
        dst.extend((x+0.025, (c*y-s*z)-0.021, (s*y+c*z)+0.07))
        normals.extend((nx, c*ny-s*nz, s*ny+c*nz))
    for point, _ in mesh(100):
        surf.extend(point)
    if sys.byteorder != 'little':
        raise RuntimeError('the benchmark currently requires a little-endian host')
    with path.open('wb') as file:
        for v in (p, src, dst, normals, surf):
            v.tofile(file)


# Storage names, lane kinds, and lengths allocated inside each timed workload.
WORK = [
    ([('nv','i',N), ('ni','j',N), ('hits','f',NQ*16)],
     'kd(p,q,nv,ni,hits,50000,10000)', 'hits', NQ*16),
    ([('iv','i',NI), ('ii','j',NI), ('ih','f',NI*2), ('moved','f',NI*3), ('pose','f',13),
      ('mat','f',42), ('row','f',7), ('u','f',6), ('delta','f',12), ('composed','f',12), ('metrics','f',NI*2), ('frame','f',4)],
     'register_cloud(src,dst,ns,4096,iv,ii,ih,moved,pose,mat,row,u,delta,composed,metrics,frame)', 'pose', 13),
    ([('pv','i',NN), ('pi','j',NN), ('ph','f',NN*32), ('a','f',18), ('norm','f',NN*4)],
     'normal(surf,10000,pv,pi,ph,a,norm)', 'norm', NN*4),
]


HEADER = {
    'c': r'''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static void fail(void) { fputs("point-cloud kernel failed\n", stderr); exit(1); }
static uint64_t nanos(void) { struct timespec t; if (clock_gettime(CLOCK_MONOTONIC, &t)) fail(); return (uint64_t)t.tv_sec*1000000000 + t.tv_nsec; }
static void *alloc(size_t n, size_t s) { void *v = calloc(n,s); if (!v) fail(); return v; }
static int64_t hash32(int64_t h, int64_t q) { return ((uint32_t)h ^ (uint32_t)q) * UINT32_C(16777619); }
''',
    'rs': '''#![allow(unused_mut, unused_assignments, unused_variables, unused_parens)]
use std::time::Instant;
fn fail() -> ! { panic!("point-cloud kernel failed") }
fn hash32(h: i64, q: i64) -> i64 { ((h as u32) ^ (q as u32)).wrapping_mul(16777619) as i64 }
fn cos(x: f64) -> f64 { x.cos() }
''',
    'go': '''package main
import ("encoding/binary"; "fmt"; "os"; "math"; "time")
func fail() { panic("point-cloud kernel failed") }
func hash32(h int, q int) int { return int((uint32(h)^uint32(q))*16777619) }
func finite(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x,0) }
func cos(x float64) float64 { return math.Cos(x) }
''',
    'js': ''''use strict';
const fs = require('node:fs');
const cos = Math.cos;
function fail() { throw new Error('point-cloud kernel failed'); }
function hash32(h,q) { return Math.imul(h^q,16777619) >>> 0; }
''',
}


def emitter(lang):
    # Use the repository's small benchmark emitter, with packed integer buffers
    # and integral division added for the KD node codec.
    spec = importlib.util.spec_from_file_location('orbital_emitter', HERE.parent/'orbital'/'emit.py')
    shared = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(shared)
    shared.TYPES['c'].update(bool='bool', I='const int64_t *', J='int64_t *', K='const int32_t *', L='int32_t *')
    shared.TYPES['go'].update(bool='bool', I='[]int', J='[]int', K='[]int32', L='[]int32')
    shared.TYPES['rs'].update(bool='bool', I='&[i64]', J='&mut [i64]', K='&[i32]', L='&mut [i32]')

    class PackedEmitter(shared.Emitter):
        def kind(self, node):
            if isinstance(node, ast.Subscript):
                return {'I':'int', 'J':'int', 'K':'int', 'L':'int'}.get(self.kind(node.value),'float')
            if isinstance(node, ast.Call) and node.func.id == 'median_select':
                raise ValueError('median_select has no scalar return')
            return super().kind(node)

        def expr(self, node):
            if isinstance(node, ast.Constant) and isinstance(node.value, bool):
                return str(node.value).lower()
            if isinstance(node, ast.BinOp) and isinstance(node.op, ast.FloorDiv):
                s = f'({self.expr(node.left)} / {self.expr(node.right)})'
                return f'Math.trunc({s})' if self.lang == 'js' else s
            if isinstance(node, ast.Subscript) and self.kind(node.value) in ('K','L'):
                s = super().expr(node)
                return {'go': f'int({s})', 'rs': f'({s} as i64)'}.get(self.lang, s)
            if isinstance(node, ast.UnaryOp) and self.lang == 'js':
                return f'({"!" if isinstance(node.op, ast.Not) else "-"}{self.expr(node.operand)})'
            return super().expr(node)

        def statement(self, node):
            if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Subscript) and self.kind(node.targets[0].value) == 'L':
                target = super().expr(node.targets[0])
                value = self.expr(node.value)
                rhs = {'go': f'int32({value})', 'rs': f'({value}) as i32'}.get(self.lang, value)
                self.put(f'{target} = {rhs};')
            else:
                super().statement(node)

    return PackedEmitter(lang)


def alloc(lang, name, kind, n):
    t = {'f': ['double','f64','float64','Float64Array'], 'i': ['int64_t','i64','int','Float64Array'],
         'j': ['int32_t','i32','int32','Int32Array']}[kind]
    return {'c':f'{t[0]} *{name}=alloc({n},sizeof(*{name}));',
            'rs':f'let {name}=&mut vec![{("0.0" if kind=="f" else "0")}_{t[1]};{n}][..];',
            'go':f'{name}:=make([]{t[2]},{n});', 'js':f'const {name}=new {t[3]}({n});'}[lang]


def driver(lang):
    out = [
        {'c': f'''int main(int argc,char **argv) {{
    if (argc!=2) fail();
    double *all=alloc({TOTAL},sizeof(double)); FILE *fp=fopen(argv[1],"rb");
    if (!fp || fread(all,sizeof(double),{TOTAL},fp)!={TOTAL} || fgetc(fp)!=EOF) fail();
    fclose(fp);''',
         'rs': f'''fn main() {{
    let raw=std::fs::read(std::env::args_os().nth(1).unwrap()).unwrap();
    assert_eq!(raw.len(),{TOTAL}*8);
    let all:Vec<f64>=raw.chunks_exact(8).map(|r|f64::from_le_bytes(r.try_into().unwrap())).collect();''',
         'go': f'''func main() {{
    f,e:=os.Open(os.Args[1]); if e!=nil {{ panic(e) }}; defer f.Close();
    all:=make([]float64,{TOTAL}); if e:=binary.Read(f,binary.LittleEndian,all); e!=nil {{ panic(e) }};''',
         'js': f'''const raw=fs.readFileSync(process.argv[2]);
    if(raw.length!=={TOTAL}*8) fail();
    const all=new Float64Array(raw.buffer,raw.byteOffset,{TOTAL});'''}[lang]]
    i = 0
    for name, size in zip(['p','q','src','dst','ns','surf'], WIDTHS):
        stop = i+size
        out.append({'c':f'const double *{name}=all+{i};', 'rs':f'let {name}=&all[{i}..{stop}];',
                    'go':f'{name}:=all[{i}:{stop}];', 'js':f'const {name}=all.subarray({i},{stop});'}[lang])
        i = stop
    if lang == 'js':
        out.append('for(let pass=0;pass<=2;++pass) {')
    for i, (work, call, result, size) in enumerate(WORK):
        out.append({'c': f'uint64_t t{i}=nanos();', 'rs':f'let t{i}=Instant::now();', 'go':f't{i}:=time.Now();',
                    'js':f'const t{i}=process.hrtime.bigint();'}[lang])
        out.extend(alloc(lang, *buf) for buf in work)
        out.append(call+';')
        out.append({'c':f'uint64_t d{i}=nanos()-t{i};', 'rs':f'let d{i}=t{i}.elapsed().as_nanos();',
                    'go':f'd{i}:=time.Since(t{i}).Nanoseconds();', 'js':f'const d{i}=process.hrtime.bigint()-t{i};'}[lang])
    if lang == 'js':
        out.append('if(pass!==2) continue;')
    values = ','.join([f'd{i}' for i in range(3)]+[f'checksum({w},{n})' for _,_,w,n in WORK])
    if lang == 'c':
        fmt = ' " " '.join(['"%" PRIu64']*3+['"%" PRId64']*3)
        out.append(f'printf({fmt} "\\n",{values});')
        out.extend(f'free({name});' for work,_,_,_ in WORK for name,_,_ in work)
        out.append('free(all); return 0;')
    elif lang == 'rs':
        out.append(f'println!("{{}} {{}} {{}} {{}} {{}} {{}}",{values});')
    elif lang == 'go':
        out.append(f'fmt.Println({values});')
    else:
        out.append(f'console.log([{values}].join(" "));')
    out.append('}')
    return '\n'.join(out)+'\n'


def emit(dest):
    funcs = [n for n in ast.parse((HERE/'baseline.py').read_text()).body if isinstance(n, ast.FunctionDef)
             and n.name not in ('fail','hash32')]
    for lang, header in HEADER.items():
        e = emitter(lang)
        for func in funcs:
            e.function(func)
        (dest/f'arm.{lang}').write_text(header+'\n'.join(e.lines)+'\n'+driver(lang))
    fixture(dest/'fixture.bin')


def python_arm(path):
    import numpy as np
    all0 = np.fromfile(path, dtype='<f8')
    if len(all0) != TOTAL:
        b.fail()
    data = memoryview(all0)
    p,q,src,dst,ns,surf = [data[a:z] for a,z in zip([0,*np.cumsum(WIDTHS)],np.cumsum(WIDTHS))]

    def storage(work):
        return [memoryview(np.zeros(n,dtype={'f':'float64','i':'int64','j':'int32'}[kind])) for _,kind,n in work]

    start = time.perf_counter_ns(); nv,ni,hits = storage(WORK[0][0]); b.kd(p,q,nv,ni,hits,N,NQ); t0 = time.perf_counter_ns()-start
    start = time.perf_counter_ns(); iv,ii,ih,moved,pose,mat,row,u,delta,composed,metrics,frame = storage(WORK[1][0])
    b.register_cloud(src,dst,ns,NI,iv,ii,ih,moved,pose,mat,row,u,delta,composed,metrics,frame); t1 = time.perf_counter_ns()-start
    start = time.perf_counter_ns(); pv,pi,ph,a,norm = storage(WORK[2][0]); b.normal(surf,NN,pv,pi,ph,a,norm); t2 = time.perf_counter_ns()-start
    print(t0,t1,t2,b.checksum(hits,len(hits)),b.checksum(pose,len(pose)),b.checksum(norm,len(norm)))


if __name__ == '__main__':
    action, path = sys.argv[1:]
    {'emit': emit, 'python': python_arm}[action](Path(path))
