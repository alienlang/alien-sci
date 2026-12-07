"""Generate the shared binary64 fixtures and native baseline programs for MVG."""
import ast
import importlib.util
from pathlib import Path
import sys
import time

import numpy as np
import reference as ref

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("mvg_native", HERE.parent / "mplan" / "emit.py")
shared = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shared)

WORK = (("ba_run", (144, 600, 3200, 3200), 744),
        ("hom_run", (800, 800), 409),
        ("epnp_run", (60000, 40000), 6000))
SIZES = tuple(n for _, sizes, _ in WORK for n in sizes)
TOTAL = sum(SIZES)
TREE = [n for n in ast.parse((HERE / "reference.py").read_text()).body
        if isinstance(n, ast.FunctionDef) and n.returns is not None]
FUNCTIONS = {f.name: f for f in TREE}


def written_arguments():
    """Finds transitively mutated packed arguments for Rust's disjoint borrows."""
    changes = {f.name: set() for f in TREE}
    again = True
    while again:
        again = False
        for fn in TREE:
            names = [a.arg for a in fn.args.args]
            out = changes[fn.name]
            old = len(out)
            for node in ast.walk(fn):
                if isinstance(node, ast.Subscript) and isinstance(node.ctx, ast.Store):
                    if isinstance(node.value, ast.Name) and node.value.id in names:
                        out.add(names.index(node.value.id))
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in changes:
                    for j in tuple(changes[node.func.id]):
                        if isinstance(node.args[j], ast.Name) and node.args[j].id in names:
                            out.add(names.index(node.args[j].id))
            again = again or len(out) != old
    return changes


MUTABLE = written_arguments()


class Native(shared.Native):
    """Extends the shared scalar emitter with counted loops and read-only Rust slices."""
    def typ(self, a):
        if isinstance(a, ast.Name) and a.id == "bool":
            return "bool"
        return super().typ(a)

    def expr(self, n):
        if isinstance(n, ast.Constant) and isinstance(n.value, bool):
            return str(n.value).lower()
        if isinstance(n, ast.Call) and isinstance(n.func, ast.Name):
            fn = n.func.id
            if fn == "integer":
                x = self.expr(n.args[0])
                return {"c": f"((int32_t)({x}))", "rs": f"(({x}) as i32)", "go": f"int({x})", "js": f"Math.trunc({x})"}[self.lang]
            if self.lang == "rs" and fn in FUNCTIONS:
                args = []
                for i, arg in enumerate(n.args):
                    v = self.expr(arg)
                    if isinstance(arg, ast.Name) and arg.id in self.local_buffers:
                        v = ("&mut " if i in MUTABLE[fn] else "&") + v
                    args.append(v)
                return f"{fn}({', '.join(args)})"
        return super().expr(n)

    def stmt(self, n, depth):
        w = "    " * depth
        if isinstance(n, ast.Expr) and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str):
            return ""
        if isinstance(n, (ast.If, ast.While)) and self.lang in ("c", "js"):
            keyword = "if" if isinstance(n, ast.If) else "while"
            condition = self.expr(n.test)
            if isinstance(n.test, (ast.Compare, ast.BoolOp, ast.UnaryOp)):
                condition = condition[1:-1]
            text = f"{w}{keyword} ({condition}) {{\n{self.body(n.body, depth+1)}\n{w}}}"
            return text if not n.orelse else text + f" else {{\n{self.body(n.orelse, depth+1)}\n{w}}}"
        if isinstance(n, ast.For):
            assert not n.orelse and isinstance(n.target, ast.Name) and n.iter.func.id == "range"
            args = list(map(self.expr, n.iter.args))
            lo, hi = ("0", args[0]) if len(args) == 1 else args
            i = n.target.id
            header = {"c": f"for (int32_t {i} = {lo}; {i} < {hi}; ++{i})", "rs": f"for {i} in ({lo})..({hi})",
                      "go": f"for {i} := {lo}; {i} < {hi}; {i}++", "js": f"for (let {i} = {lo}; {i} < {hi}; ++{i})"}[self.lang]
            return f"{w}{header} {{\n{self.body(n.body, depth+1)}\n{w}}}"
        if isinstance(n, ast.AnnAssign) and isinstance(n.value, ast.Call) and n.value.func.id in ("zeros", "izeros"):
            name = n.target.id
            size = self.expr(n.value.args[0])
            f = n.value.func.id == "zeros"
            if self.lang == "c":
                typ = "double" if f else "int32_t"
                return f"{w}{typ} {name}[{size}]; memset({name}, 0, sizeof {name});"
            if self.lang == "rs":
                self.local_buffers.add(name)
                typ, z = ("f64", "0.0") if f else ("i32", "0")
                return f"{w}let mut {name}: Vec<{typ}> = vec![{z}; ({size}) as usize];"
        return super().stmt(n, depth)

    def function(self, fn):
        if self.lang != "rs":
            return super().function(fn)
        self.local_buffers.clear()
        args = []
        for i, a in enumerate(fn.args.args):
            t = self.typ(a.annotation)
            if i not in MUTABLE[fn.name]:
                t = t.replace("&mut ", "&")
            args.append(f"mut {a.arg}: {t}")
        return f"fn {fn.name}({', '.join(args)}) -> {self.typ(fn.returns)} {{\n{self.body(fn.body)}\n}}\n"


def checksum(data):
    x = np.asarray(data, dtype=np.float64)
    assert np.all(np.isfinite(x)) and np.all(np.abs(x) < 1000)
    q = np.copysign(np.floor(np.abs(x) * 1e6 + 0.5), x).astype(np.int64)
    h = 2166136261
    for v in q.tolist():
        h = ((h ^ (v & 0xFFFFFFFF)) * 16777619) & 0xFFFFFFFF
    return h


def fixture(path):
    """Uses physical projections with planted transforms and an exact inlier mask."""
    rng = np.random.Generator(np.random.PCG64(159724))
    eye = [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0]
    a, b, j0, j1 = [0.0] * 2, [0.0] * 2, [0.0] * 12, [0.0] * 6
    p, p0 = [0.0] * 144, [0.0] * 144
    for i in range(12):
        truth = [0.0]*12
        ref.exp_pose(eye, 0, [0.003*i, 0.014*i, 0.002*i, -0.155*i, 0.04*(i%3), 0.027*i], 0, truth)
        p[12*i:12*i+12] = truth
        q = [0.0]*12
        if i == 0:
            q[:] = truth
        else:
            ref.exp_pose(truth, 0, [0.013, -0.007*(i%3), 0.012, 0.075, -0.05, 0.088], 0, q)
        p0[12*i:12*i+12] = q
    x = rng.uniform((-1.2,-1.0,3.5), (1.2,1.0,7.0), size=(200,3)).ravel().tolist()
    xp = (np.asarray(x)+rng.uniform(-0.13,0.13,size=600)).tolist()
    xp[2] = x[2]
    ix, pix = [], []
    for q in range(200):
        for j in range(8):
            c = (q*3+j*5)%12
            assert ref.project(p,12*c,x,3*q,480.0,a,j0,j1,False)
            ix.extend((c,q))
            pix.extend(a)
    h = [1.2,-0.17,0.25,0.18,0.92,-0.13,0.09,-0.08,1.0]
    hx = rng.uniform(-1.,1.,size=(400,2)).ravel().tolist()
    hy, keep = [], []
    for i in range(400):
        u,w = hx[2*i:2*i+2]
        z = h[6]*u+h[7]*w+h[8]
        yes = i%20 >= 7
        keep.append(float(yes))
        hy.extend(((h[0]*u+h[1]*w+h[2])/z,(h[3]*u+h[4]*w+h[5])/z) if yes else
                  (3.0 + rng.uniform(-1.0,1.0), -3.0 + rng.uniform(-1.0,1.0)))
    xx, xy, poses = [], [], []
    for i in range(500):
        cloud = rng.uniform((-1.3,-1.0,2.7), (1.3,1.0,6.5), size=(40,3)).ravel().tolist()
        true = [0.0]*12
        step = rng.uniform((-0.18,-0.25,-0.09,-0.53,-0.21,0.11), (0.18,0.25,0.09,0.53,0.21,0.39)).tolist()
        ref.exp_pose(eye, 0, step, 0, true)
        poses.extend(true)
        xx.extend(cloud)
        for j in range(40):
            assert ref.project(true,0,cloud,3*j,24.0,b,j0,j1,False)
            xy.extend(b)
    all_data = p0+xp+ix+pix+hx+hy+xx+xy
    assert len(all_data) == TOTAL
    np.asarray(all_data, dtype="<f8").tofile(path)
    return (checksum(p+x), checksum(h+keep), checksum(poses))


HEADER = {
    "c": r'''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static void fail(void) { fputs("invalid MVG benchmark output or fixture\n",stderr); exit(1); }
static uint64_t ns(void) { struct timespec t; if(clock_gettime(CLOCK_MONOTONIC,&t)) fail(); return (uint64_t)t.tv_sec*1000000000+t.tv_nsec; }
static uint32_t lcg(uint32_t s) { return s*UINT32_C(1664525)+UINT32_C(1013904223); }
static int32_t sample_index(uint32_t s,int32_t n) { return (int32_t)(((uint64_t)s*(uint64_t)n)>>32); }
static uint32_t hash(const double *a,int n) { uint32_t h=2166136261u; for(int i=0;i<n;++i) { double x=a[i]; if(!isfinite(x)||fabs(x)>=1000) fail(); int32_t q=(int32_t)copysign(floor(fabs(x)*1e6+0.5),x); h=(h^(uint32_t)q)*16777619u; } return h; }
#define abs fabs
''',
    "rs": r'''#![allow(unused_mut, unused_parens, unused_assignments, unused_variables)]
use std::{fs,time::Instant};
fn lcg(s:u32)->u32 { s.wrapping_mul(1664525).wrapping_add(1013904223) }
fn sample_index(s:u32,n:i32)->i32 { (((s as u64)*(n as u64))>>32) as i32 }
fn hash(a:&[f64])->u32 { let mut h=2166136261u32; for &x in a { assert!(x.is_finite()&&x.abs()<1000.0); let q=(x.abs()*1e6+0.5).floor().copysign(x) as i32; h=(h^q as u32).wrapping_mul(16777619); } h }
''',
    "go": r'''package main
import ("encoding/binary"; "fmt"; "math"; "os"; "time")
func lcg(s uint32) uint32 { return s*1664525+1013904223 }
func sample_index(s uint32,n int) int { return int((uint64(s)*uint64(n))>>32) }
func hash(a []float64) uint32 { h:=uint32(2166136261); for _,x:=range a { if !(math.Abs(x)<1000) { panic("invalid MVG output") }; q:=int32(math.Copysign(math.Floor(math.Abs(x)*1e6+0.5),x)); h=(h^uint32(q))*16777619 }; return h }
''',
    "js": r'''"use strict";
const fs = require("node:fs");
const {performance} = require("node:perf_hooks");
function lcg(s) { return (Math.imul(s,1664525)+1013904223)>>>0; }
function sample_index(s,n) { return Math.floor(s*n/4294967296); }
function hash(a) { let h=2166136261; for(const x of a) { if (!(Math.abs(x)<1000)) throw Error("invalid MVG output"); const q=Math.sign(x)*Math.floor(Math.abs(x)*1e6+0.5); h=Math.imul(h^q,16777619)>>>0; } return h; }
''',
}


def harness(lang):
    if lang == "c":
        start = [f"""int main(int ac,char **av) {{
    if(ac!=2) fail();
    FILE *f=fopen(av[1],"rb"); if(!f) fail();
    double x[{TOTAL}]; if(fread(x,sizeof *x,{TOTAL},f)!={TOTAL} || fgetc(f)!=EOF) fail();
    if(fclose(f)) fail();"""]
    elif lang == "rs":
        start = [f"""fn main() {{
    let raw=fs::read(std::env::args().nth(1).unwrap()).unwrap(); assert_eq!(raw.len(),{TOTAL}*8);
    let x:Vec<f64>=raw.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect();"""]
    elif lang == "go":
        start = [f"""func main() {{
    raw,err:=os.ReadFile(os.Args[1]); if err!=nil || len(raw)!={TOTAL}*8 {{ panic("invalid MVG fixture") }}
    x:=make([]float64,{TOTAL}); for i:=range x {{ x[i]=math.Float64frombits(binary.LittleEndian.Uint64(raw[i*8:])) }}"""]
    else:
        start = [f"""const raw=fs.readFileSync(process.argv[2]);
if(raw.length!=={TOTAL}*8) throw Error("invalid MVG fixture");
const x=new Float64Array({TOTAL}); for(let i=0;i<x.length;++i) x[i]=raw.readDoubleLE(8*i);"""]
    base = 0
    index = 0
    for work, sizes, out in WORK:
        parts = []
        for w in sizes:
            parts.append({"c":f"x+{base}", "rs":f"&x[{base}..{base+w}]", "go":f"x[{base}:{base+w}]", "js":f"x.subarray({base},{base+w})"}[lang])
            base += w
        buffer = f"out{index}"
        args = ",".join(parts+["&mut "+buffer if lang=="rs" else buffer])
        call = f"{work}({args})"
        if lang == "c":
            start.append(f"    double {buffer}[{out}]={{0}}; uint64_t t{index}=ns(); {call}; t{index}=ns()-t{index};")
        elif lang == "rs":
            start.append(f"    let mut {buffer}=vec![0.0;{out}]; let t{index}=Instant::now(); {call}; let t{index}=t{index}.elapsed().as_nanos();")
        elif lang == "go":
            start.append(f"    {buffer}:=make([]float64,{out}); t{index}a:=time.Now(); {call}; t{index}:=time.Since(t{index}a).Nanoseconds()")
        else:
            warm = 3 if index < 2 else 2
            start.append(f"const {buffer}=new Float64Array({out}); for(let i=0;i<{warm};++i) {call};")
            start.append(f"const t{index}a=performance.now(); {call}; const t{index}=Math.round((performance.now()-t{index}a)*1e6);")
        index += 1
    start += {
        "c":[r'    printf("%" PRIu64 " %" PRIu64 " %" PRIu64 " %" PRIu32 " %" PRIu32 " %" PRIu32 "\n", t0,t1,t2,hash(out0,744),hash(out1,409),hash(out2,6000));', "    return 0;", "}"],
        "rs":['    println!("{} {} {} {} {} {}",t0,t1,t2,hash(&out0),hash(&out1),hash(&out2));','}'],
        "go":['    fmt.Println(t0,t1,t2,hash(out0),hash(out1),hash(out2))','}'],
        "js":['console.log(t0,t1,t2,hash(out0),hash(out1),hash(out2));'],
    }[lang]
    return "\n".join(start)+"\n"


def emit(root):
    for lang in HEADER:
        n = Native(lang)
        program = HEADER[lang] + "\n".join(n.function(fn) for fn in TREE) + harness(lang)
        (root / ("arm."+lang)).write_text(program)
    print(*fixture(root/"fixture.bin"))


def python_arm(path):
    raw = np.fromfile(path, dtype="<f8")
    assert raw.size == TOTAL
    pos = 0
    timings, checks = [], []
    for name, sizes, n in WORK:
        chunks = []
        for s in sizes:
            chunks.append(raw[pos:pos+s].tolist())
            pos += s
        out = [0.0]*n
        start = time.perf_counter_ns()
        getattr(ref, name)(*chunks,out)
        timings.append(time.perf_counter_ns()-start)
        checks.append(checksum(out))
    print(*timings,*checks)


if __name__ == "__main__":
    mode, arg = sys.argv[1:]
    if mode == "emit":
        emit(Path(arg))
    elif mode == "python":
        python_arm(Path(arg))
    else:
        raise SystemExit("usage: emit.py {emit DIRECTORY | python FIXTURE}")
