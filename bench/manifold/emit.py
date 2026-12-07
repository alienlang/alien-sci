import ast, copy, pathlib, sys
p=pathlib.Path(__file__).parent
src=(p/'portable.py').read_text()
funcs={f.name:f for f in ast.parse(src).body}
PRE={
'c':'''#define _POSIX_C_SOURCE 200809L
#include <inttypes.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef int64_t I64;
typedef double *DV;
typedef I64 *JV;
static DV dnew(I64 n) { DV a = calloc((size_t)n, sizeof(*a)); if (!a) abort(); return a; }
static JV jnew(I64 n) { JV a = calloc((size_t)n, sizeof(*a)); if (!a) abort(); return a; }
static void dropd(DV x) { free(x); }
static void dropj(JV x) { free(x); }
static I64 quant(double x) { if (!isfinite(x)) abort(); return (I64)(0.5 + 1e6*x); }
''',
'go':'''package main
import ("fmt"; "math"; "os"; "strconv"; "time")
type I64 = int64
type DV = []float64
type JV = []int64
func dnew(n I64) DV { return make(DV,n) }
func jnew(n I64) JV { return make(JV,n) }
func dropd(x DV) {}
func dropj(x JV) {}
func truth(x bool) I64 { if x { return 1 }; return 0 }
func quant(x float64) I64 { if math.IsNaN(x) || math.IsInf(x,0) { panic("nonfinite score") }; return I64(0.5 + 1e6*x) }
''',
'rs':'''// Arithmetic is native binary64; these transparent vector wrappers retain bounds checks.
use std::{ops::{Index, IndexMut}, time::Instant};
type I64 = i64;
struct Buf<T>(Vec<T>);
impl<T> Index<I64> for Buf<T> { type Output=T; fn index(&self,i:I64)->&T { &self.0[i as usize] } }
impl<T> IndexMut<I64> for Buf<T> { fn index_mut(&mut self,i:I64)->&mut T { &mut self.0[i as usize] } }
type DV=Buf<f64>;
type JV=Buf<I64>;
fn dnew(n:I64)->DV { Buf(vec![0.0;n as usize]) }
fn jnew(n:I64)->JV { Buf(vec![0;n as usize]) }
fn quant(x:f64)->I64 { assert!(x.is_finite()); (0.5 + 1e6*x) as I64 }
''',
'js':'''"use strict";
// Integer index/hash/RNG operations below are exactly representable as binary64 integers.
const dnew = n => new Float64Array(n);
const jnew = n => new Float64Array(n);
const dropd = _ => {};
const dropj = _ => {};
const quant = x => { if (!Number.isFinite(x)) throw Error("nonfinite score"); return Math.trunc(0.5+1e6*x); };
''',
'py':'''import sys
import time
from math import cos, exp, hypot, isfinite, log, sqrt
import numpy as np

D = np.ndarray
J = np.ndarray
F = float
I = int
mn = min
mx = max

def dnew(n): return np.zeros(n, dtype=np.float64)
def jnew(n): return np.zeros(n, dtype=np.int64)
def dropd(x): pass
def dropj(x): pass
def quant(x):
    if not isfinite(x): raise ValueError("nonfinite score")
    return int(0.5+1e6*x)
'''}
POST={
'c':'''static I64 clock_ns(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t)) abort();
    return (I64)t.tv_sec*1000000000+t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    const int bh = !strcmp(argv[1], "bh"), met = !strcmp(argv[1], "metric");
    if (!bh && !met && strcmp(argv[1], "exact")) return 2;
    const int rounds = atoi(argv[2]);
    if (rounds < 1 || rounds > 10) return 2;
    const I64 n = met ? 250 : (bh ? 1200 : 400);
    DV x = fixture(n,16, n/5,37), s = met ? fixture(250,2,250,73) : NULL;
    JV check = jnew(3);
    for (int i = 0; i < rounds; ++i) {
        I64 t = clock_ns();
        if (met) metric(x,s,check); else tsne(x,n,bh ? 200 : 250,bh,check);
        printf("%" PRId64 " %" PRId64 ":%" PRId64 ":%" PRId64 "\\n", clock_ns()-t,check[0],check[1],check[2]);
    }
    dropd(x); dropd(s); dropj(check); return 0;
}
''',
'go':'''func main() {
    if len(os.Args)!=3 { panic("expected workload and round count") }
    name:=os.Args[1]; rounds, err:=strconv.Atoi(os.Args[2]); if err!=nil || rounds<1 || rounds>10 { panic("invalid rounds") }
    var n, steps, bh I64 = 400,250,0
    if name=="bh" { n,steps,bh=1200,200,1 } else if name=="metric" { n=250 } else if name!="exact" { panic("unknown workload") }
    x:=fixture(n,16,n/5,37); seed:=fixture(250,2,250,73); sum:=jnew(3)
    for i:=0; i<rounds; i++ { t:=time.Now(); if name=="metric" { metric(x,seed,sum) } else { tsne(x,n,steps,bh,sum) }; fmt.Printf("%d %d:%d:%d\\n",time.Since(t).Nanoseconds(),sum[0],sum[1],sum[2]) }
}
''',
'rs':'''fn main() {
    let args:Vec<String>=std::env::args().collect(); assert_eq!(args.len(),3);
    let (n,steps,bh)=match args[1].as_str() { "metric"=>(250,0,0), "exact"=>(400,250,0), "bh"=>(1200,200,1), _=>panic!("unknown workload") };
    let rounds:i64=args[2].parse().expect("rounds"); assert!((1..=10).contains(&rounds));
    let mut x=fixture(n,16,n/5,37); let mut seed=fixture(250,2,250,73); let mut sum=jnew(3);
    for _ in 0..rounds { let t=Instant::now(); if steps==0 { metric(&mut x,&mut seed,&mut sum); } else { tsne(&mut x,n,steps,bh,&mut sum); }; println!("{} {}:{}:{}",t.elapsed().as_nanos(),sum[0],sum[1],sum[2]); }
}
''',
'js':'''const [name, reps] = process.argv.slice(2);
const rounds = Number(reps);
if (!Number.isInteger(rounds) || rounds < 1 || rounds > 10) throw Error("invalid rounds");
const [n,steps,bh] = name === "metric" ? [250,0,0] : name === "exact" ? [400,250,0] : name === "bh" ? [1200,200,1] : [];
if (!n) throw Error("unknown workload");
const x=fixture(n,16,n/5,37), seed=fixture(250,2,250,73), sum=jnew(3);
for (let i=0; i<rounds; i++) {
  const t=process.hrtime.bigint();
  if (steps===0) metric(x,seed,sum); else tsne(x,n,steps,bh,sum);
  console.log(`${process.hrtime.bigint()-t} ${sum[0]}:${sum[1]}:${sum[2]}`);
}
''',
'py':'''if __name__ == '__main__':
    name, raw = sys.argv[1:]
    n, steps, bh = {"metric": (250,0,0), "exact": (400,250,0), "bh": (1200,200,1)}[name]
    rounds = int(raw)
    if not 1 <= rounds <= 10: raise ValueError("round count")
    x, seed, check = fixture(n,16,n//5,37), fixture(250,2,250,73), jnew(3)
    for _ in range(rounds):
        t = time.perf_counter_ns()
        if steps == 0: metric(x,seed,check)
        else: tsne(x,n,steps,bh,check)
        print(f"{time.perf_counter_ns()-t} {check[0]}:{check[1]}:{check[2]}", flush=True)
'''}
OPS={ast.Add:'+',ast.Sub:'-',ast.Mult:'*',ast.Div:'/',ast.FloorDiv:'/',ast.Mod:'%',ast.Eq:'==',ast.NotEq:'!=',ast.Gt:'>',ast.GtE:'>=',ast.Lt:'<',ast.LtE:'<=',ast.And:'&&',ast.Or:'||',ast.USub:'-'}

def types(l,t):
    return {'int':'I64','float':{'c':'double','go':'float64','rs':'f64'}.get(l),'D':'DV','J':'JV','None':{'c':'void','go':'','rs':'()'}.get(l)}[t]

def render(l,f):
    args={a.arg:a.annotation.id for a in f.args.args}
    vartype=args | {n.target.id:n.annotation.id for n in ast.walk(f) if isinstance(n,ast.AnnAssign)}
    mut={n.target.id for n in ast.walk(f) if isinstance(n,ast.AugAssign) and isinstance(n.target,ast.Name)}
    mut|={a.id for n in ast.walk(f) if isinstance(n,ast.Assign) for a in n.targets if isinstance(a,ast.Name)}
    mut|={k for k,v in vartype.items() if v in ('D','J')}
    def ex(n):
        if isinstance(n,ast.Name): return n.id
        if isinstance(n,ast.Constant): return repr(n.value)
        if isinstance(n,ast.Subscript): return f'{ex(n.value)}[{ex(n.slice)}]'
        if isinstance(n,ast.BinOp):
            s=f'({ex(n.left)} {OPS[type(n.op)]} {ex(n.right)})'
            return 'Math.trunc'+s if l=='js' and isinstance(n.op,ast.FloorDiv) else s
        if isinstance(n,ast.UnaryOp): return '('+OPS[type(n.op)]+ex(n.operand)+')'
        if isinstance(n,ast.Compare):
            op=OPS[type(n.ops[0])]
            return f'({ex(n.left)} {op} {ex(n.comparators[0])})'
        if isinstance(n,ast.BoolOp): return '('+(' '+OPS[type(n.op)]+' ').join(map(ex,n.values))+')'
        if isinstance(n,ast.Call):
            name=n.func.id; vals=[ex(a) for a in n.args]
            if name=='I': return {'c':f'((I64)({vals[0]}))','go':f'truth({vals[0]})','rs':f'(({vals[0]}) as I64)','js':f'Number({vals[0]})'}[l]
            if name=='F': return {'c':f'((double)({vals[0]}))','go':f'float64({vals[0]})','rs':f'(({vals[0]}) as f64)','js':vals[0]}[l]
            if name in ('abs','mn','mx','sqrt','exp','log','cos','hypot'):
                if l=='rs': return 'f64::'+{'mn':'min','mx':'max','log':'ln'}.get(name,name)+'('+', '.join(vals)+')'
                if l=='go': name='math.'+{'mn':'Min','mx':'Max'}.get(name,name.capitalize())
                elif l=='js': name='Math.'+{'mn':'min','mx':'max'}.get(name,name)
                else: name={'abs':'fabs','mn':'fmin','mx':'fmax'}.get(name,name)
            if l=='rs' and name in funcs:
                for j,(a,b) in enumerate(zip(n.args,funcs[name].args.args)):
                    if b.annotation.id in ('D','J') and a.id not in args: vals[j]='&mut '+vals[j]
            return name+'('+', '.join(vals)+')'
        raise ValueError(ast.dump(n))
    def block(nodes,depth):
        lines=[]; d='    '*depth
        def line(s): lines.append(d+s)
        def inside(xs): lines.extend(block(xs,depth+1))
        def term(s): line(s+('' if l=='go' else ';'))
        for n in nodes:
            if isinstance(n,ast.AnnAssign):
                t,v,x=n.annotation.id,n.target.id,ex(n.value)
                if l=='c': term(f'{types(l,t)} {v} = {x}')
                elif l=='go': term(f'var {v} {types(l,t)} = {x}')
                elif l=='rs': term(f'let {"mut " if v in mut else ""}{v}: {types(l,t)} = {x}')
                else: term(f'{"let" if v in mut else "const"} {v} = {x}')
            elif isinstance(n,ast.Assign):
                lhs=ex(n.targets[0]); rhs=ex(n.value)
                if l=='rs' and isinstance(n.value,ast.Call) and n.value.func.id=='tree':
                    term('let child = '+rhs); term(lhs+' = child')
                else: term(lhs+' = '+rhs)
            elif isinstance(n,ast.AugAssign):
                lhs=ex(n.target); rhs=ex(n.value)
                if l=='rs' and isinstance(n.target,ast.Subscript):
                    if any(isinstance(k,ast.Name) and k.id==n.target.value.id for k in ast.walk(n.value)):
                        term('let right = '+rhs); rhs='right'
                term(lhs+' '+OPS[type(n.op)]+'= '+rhs)
            elif isinstance(n,ast.Expr):
                if l=='rs' and n.value.func.id in ('dropd','dropj'): term('drop('+ex(n.value.args[0])+')')
                elif l=='rs' and n.value.func.id=='repulse' and isinstance(n.value.args[5],ast.Subscript):
                    term('let child = '+ex(n.value.args[5])); n.value.args[5]=ast.Name(id='child'); term(ex(n.value))
                else: term(ex(n.value))
            elif isinstance(n,ast.If):
                q=n; prefix='if';
                while 1:
                    test=ex(q.test); line(prefix+' '+test+' {'); inside(q.body)
                    if len(q.orelse)==1 and isinstance(q.orelse[0],ast.If): q=q.orelse[0]; prefix='} else if'
                    else: break
                if q.orelse: line('} else {'); inside(q.orelse)
                line('}')
            elif isinstance(n,ast.While):
                line(('for' if l=='go' else 'while')+' '+ex(n.test)+' {'); inside(n.body); line('}')
            elif isinstance(n,ast.For):
                v=n.target.id; a=[ex(a) for a in n.iter.args]; start,end=(('0',a[0]) if len(a)==1 else a[:2]); down=len(a)==3
                if l=='rs':
                    body=f'({end}+1..={start}).rev()' if down else f'{start}..{end}'
                    if not any(isinstance(k,ast.Name) and k.id==v for o in n.body for k in ast.walk(o)): v='_'+v
                    line(f'for {v} in {body} {{')
                elif l in ('go','js','c'):
                    dcl={'go':f'{v} := I64({start})','js':f'let {v} = {start}','c':f'I64 {v} = {start}'}[l]
                    decl=f'{dcl}; {v} {">" if down else "<"} {end}; {v}{"--" if down else "++"}'
                    line(('for '+decl if l=='go' else 'for ('+decl+')')+' {')
                inside(n.body); line('}')
            elif isinstance(n,ast.Break): term('break')
            elif isinstance(n,ast.Return): term('return'+(' '+ex(n.value) if n.value else ''))
            else: raise ValueError(ast.dump(n))
        return lines
    largs=[]
    for a,t in args.items():
        ty=types(l,t)
        largs.append({'c':f'{ty} {a}','go':f'{a} {ty}','js':a,'rs':f'{a}: '+('&mut ' if t in ('D','J') else '')+str(ty)}[l])
    a=', '.join(largs); rt=types(l,f.returns.id if isinstance(f.returns,ast.Name) else 'None')
    sig={'c':f'static {rt} {f.name}({a})','go':f'func {f.name}({a}) '+str(rt),'js':f'function {f.name}({a})','rs':f'fn {f.name}({a}) -> {rt}'}[l]
    return sig.rstrip()+' {\n'+'\n'.join(block(f.body,1))+'\n}\n'

out=pathlib.Path(sys.argv[1])
for l in ('c','go','rs','js','py'):
    body=src[src.index('def pm'):].strip()+'\n' if l=='py' else '\n'.join(render(l,copy.deepcopy(f)) for f in funcs.values())
    patches=(p/'numpy_patch.py').read_text() if l=='py' and (p/'numpy_patch.py').exists() else ''
    marker='#' if l=='py' else '//'
    (out/f'bench.{l}').write_text(marker+' Independent reference arm for the matched manifold workloads.\n'+PRE[l]+'\n'+body+'\n'+patches+'\n'+POST[l])
