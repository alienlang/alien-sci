"""Emit stand-alone C, Go, Rust and V8 fixture references in benchmark scratch.

The scalar kernel in scene.py is the source of truth for these baselines. Only
record definitions, typed locals, ordinary scalar operations, fixed buffers and
structured loops are supported. This is not a general Python transpiler.
"""
import ast
import pathlib
import sys

src = pathlib.Path(sys.argv[1])
out_dir = pathlib.Path(sys.argv[2])
text = src.read_text()
lines = text.splitlines()
program = ast.parse(text)
classes = {}
funcs = []
for node in program.body:
    if isinstance(node, ast.ClassDef):
        classes[node.name] = [(x.target.id, x.annotation.id) for x in node.body]
    if isinstance(node, ast.FunctionDef):
        if node.name == '_allocate': break
        funcs.append(node)


def raw(t):
    if isinstance(t, ast.Name): return t.id
    if isinstance(t, ast.Constant) and t.value is None: return 'void'
    return '[' + t.slice.id


signatures = {f.name: ([raw(a.annotation) for a in f.args.args], raw(f.returns)) for f in funcs}
signatures['checksum'] = (['[Body','int'], 'void')
for k in ['Body','Frame','Motion','int','Group','Contact','Store','Joint','Hit','V']:
    signatures['arr_'+k] = (['int'], '['+k)

BIN = {ast.Add:'+', ast.Sub:'-', ast.Mult:'*', ast.Div:'/', ast.FloorDiv:'/', ast.Mod:'%', ast.BitAnd:'&', ast.BitOr:'|',ast.LShift:'<<'}
CMP = {ast.Gt:'>', ast.GtE:'>=', ast.Lt:'<', ast.LtE:'<=', ast.Eq:'==', ast.NotEq:'!='}


def typ(t, lang, arg=False):
    if t.startswith('['):
        v = typ(t[1:],lang)
        return {'c':v+' *', 'go':'[]'+v, 'rs':('&mut ['+v+']') if arg else 'Vec<'+v+'>'}[lang]
    return {'int':{'c':'int64_t','go':'int','rs':'i64'}, 'float':{'c':'double','go':'float64','rs':'f64'}, 'bool':{'c':'bool','go':'bool','rs':'bool'}, 'void':{'c':'void','go':'','rs':'()'}}.get(t,{}).get(lang,t)


class Emit:
    def __init__(self, lang):
        self.lang = lang
        self.lines = []
        self.env = {}
        self.args = set()
        self.depth = 0

    def out(self, text): self.lines.append('    '*self.depth + text)

    def infer(self,n):
        if isinstance(n,ast.Name): return self.env[n.id]
        if isinstance(n,ast.Constant): return type(n.value).__name__
        if isinstance(n,(ast.UnaryOp,ast.IfExp)): return self.infer(n.operand if isinstance(n,ast.UnaryOp) else n.body)
        if isinstance(n,ast.Attribute): return dict(classes[self.infer(n.value)])[n.attr]
        if isinstance(n,ast.Subscript): return self.infer(n.value)[1:]
        if isinstance(n,ast.BinOp): return 'float' if 'float' in (self.infer(n.left),self.infer(n.right)) else 'int'
        if isinstance(n,ast.Call):
            f=n.func.id
            if f in classes: return f
            if f in ('float','sqrt'): return 'float'
            if f in ('min','max','int'): return 'int'
            return signatures[f][1]
        if isinstance(n,(ast.BoolOp,ast.Compare)): return 'bool'
        raise ValueError(ast.dump(n))

    def e(self, n):
        l=self.lang; e=self.e
        if isinstance(n,ast.Name):return n.id
        if isinstance(n,ast.Constant):
            if isinstance(n.value,bool): return str(n.value).lower()
            return repr(n.value)
        if isinstance(n,ast.Attribute): return e(n.value)+'.'+n.attr
        if isinstance(n,ast.Subscript):
            idx=e(n.slice)
            if l=='rs': idx='('+idx+') as usize'
            return f'{e(n.value)}[{idx}]'
        if isinstance(n,ast.Compare):
            assert len(n.ops)==1
            a=e(n.left); b=e(n.comparators[0]); op=CMP[type(n.ops[0])]
            return f'({a} {op} {b})'
        if isinstance(n,ast.BoolOp):
            op = ' && ' if isinstance(n.op,ast.And) else ' || '
            return '('+op.join(map(e,n.values))+')'
        if isinstance(n,ast.BinOp):
            a=e(n.left); b=e(n.right); op=BIN[type(n.op)]
            x=f'({a} {op} {b})'
            if l=='js' and isinstance(n.op,ast.FloorDiv): return f'Math.trunc({x})'
            return x
        if isinstance(n,ast.UnaryOp):
            return ('!' if isinstance(n.op,ast.Not) else '-')+'('+e(n.operand)+')'
        if isinstance(n,ast.IfExp):
            cond=e(n.test); a=e(n.body); b=e(n.orelse)
            if l=='rs':return f'(if {cond} {{ {a} }} else {{ {b} }})'
            if l=='go':return f'func() {typ(self.infer(n),l)} {{ if {cond} {{ return {a} }}; return {b} }}()'
            return f'({cond} ? {a} : {b})'
        if isinstance(n,ast.Call):
            f=n.func.id; args=[e(a) for a in n.args]; a=', '.join(args)
            if f.startswith('arr_'):
                t=f[4:]
                if l=='c':return f'checked_calloc({a}, sizeof({typ(t,l)}))'
                if l=='go':return f'make([]{typ(t,l)}, {a})'
                if l=='rs':return f'vec![{typ(t,l)}::default(); ({a}) as usize]'
                return f'new Array({a})'
            if f in classes:
                if l=='c':return f'({f}){{{a}}}'
                if l=='go':return f'{f}{{{a}}}'
                if l=='rs':return f'{f}{{'+', '.join(k+': '+v for (k,_),v in zip(classes[f],args))+'}'
                # Constructors return object values so V8 can use normal shapes, not dictionary properties.
                return f'{f}({a})'
            if f in ('float','int'):
                if l=='c':return f'(({typ(f,l)})({a}))'
                if l=='go':return f'{typ(f,l)}({a})'
                if l=='rs':return f'(({a}) as {typ(f,l)})'
                if f=='float':return a
                return f'Math.trunc({a})'
            if f in ('min','max'):
                f={'c':'i'+f,'go':f,'rs':'std::cmp::'+f,'js':'Math.'+f}[l]
            elif f=='sqrt':
                if l=='rs':return f'({a}).sqrt()'
                f={'c':'sqrt','go':'math.Sqrt','js':'Math.sqrt'}[l]
            elif f=='release':
                if l!='c':return ''
                f='free'
            elif l=='rs':
                for i,((want),arg) in enumerate(zip(signatures[f][0],n.args)):
                    if want.startswith('[') and isinstance(arg,ast.Name) and arg.id not in self.args:
                        args[i]='&mut '+args[i]
                a=', '.join(args)
            return f'{f}({a})'
        raise ValueError(ast.dump(n))

    def block(self, xs):
        old = self.env.copy(); self.depth+=1
        for x in xs:self.statement(x)
        self.depth-=1; self.env=old

    def statement(self, n):
        l=self.lang; e=self.e; o=self.out; end='' if l=='go' else ';'
        if isinstance(n,ast.AnnAssign):
            name = n.target.id; t=raw(n.annotation); value=e(n.value)
            self.env[name]=t
            if l=='c':o(f'{typ(t,l)} {name} = {value}{end}')
            if l=='go':o(f'var {name} {typ(t,l)} = {value}')
            if l=='rs':o(f'let mut {name}: {typ(t,l)} = {value}{end}')
            if l=='js':o(f'let {name} = {value}{end}')
        elif isinstance(n,ast.Assign):o(f'{e(n.targets[0])} = {e(n.value)}{end}')
        elif isinstance(n,ast.AugAssign):o(f'{e(n.target)} {BIN[type(n.op)]}= {e(n.value)}{end}')
        elif isinstance(n,ast.Return):o('return'+(' '+e(n.value) if n.value is not None else '')+end)
        elif isinstance(n,ast.Expr):
            x=e(n.value)
            if x:o(x+end)
        elif isinstance(n,ast.If):
            cond = e(n.test)
            if l in ('c', 'js') and not (cond.startswith('(') and cond.endswith(')')):
                cond = '(' + cond + ')'
            o(f'if {cond} {{'); self.block(n.body)
            if n.orelse:
                o('} else {'); self.block(n.orelse)
            o('}')
        elif isinstance(n,ast.While):
            o(f'{"for" if l=="go" else "while"} {e(n.test)} {{'); self.block(n.body); o('}')
        elif isinstance(n,ast.For):
            v=n.target.id; a,b=[e(x) for x in n.iter.args]; old=self.env.copy(); self.env[v]='int'
            if l=='rs':o(f'for {v} in ({a})..({b}) {{')
            elif l=='go':o(f'for {v} := {a}; {v} < {b}; {v}++ {{')
            else:o(f'for ({"int64_t" if l=="c" else "let"} {v} = {a}; {v} < {b}; ++{v}) {{')
            self.block(n.body); o('}'); self.env=old
        elif isinstance(n,ast.Break): o('break'+end)
        else: raise ValueError(ast.dump(n))

    def function(self, f):
        l=self.lang; out=self.out; name=f.name; rt=raw(f.returns)
        self.env={a.arg:raw(a.annotation) for a in f.args.args}; self.args=set(self.env)
        if l=='c':
            args=', '.join(f'{typ(t,l)} {a}' for a,t in self.env.items()); sig=f'static {typ(rt,l)} {name}({args or "void"})'
        if l=='go':
            args=', '.join(f'{a} {typ(t,l,True)}' for a,t in self.env.items()); sig=f'func {name}({args}) {typ(rt,l)}'.rstrip()
        if l=='rs':
            args=', '.join(f'{a}: {typ(t,l,True)}' for a,t in self.env.items()); sig=f'fn {name}({args}) -> {typ(rt,l)}'
        if l=='js':
            args=', '.join(self.env); sig=f'function {name}({args})'
        row=f.lineno-2
        if row>=0 and lines[row].startswith('# '):out('// '+lines[row][2:])
        out(sig+' {');self.block(f.body);out('}');out('')


heads={
'c':'''#include <inttypes.h>
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void *checked_calloc(size_t n, size_t size) {
    void *p = calloc(n, size);
    if (!p) abort();
    return p;
}

static int64_t imin(int64_t a, int64_t b) { return a < b ? a : b; }
static int64_t imax(int64_t a, int64_t b) { return a > b ? a : b; }
''',
'go':'''package main

import (
    "fmt"
    "math"
    "os"
)
''',
'rs':'#![allow(unused_mut, unused_parens)]\n',
'js':'"use strict";\n',
}
ends={
'c':'''static int64_t quantize(double a) { return 1000000000 + (int64_t)(a * 1e6); }

static void checksum(Body *bs, int64_t n) {
    int64_t h = 17;
    for (int64_t i = 0; i < n; ++i) {
        for (int64_t j = 0; j < 3; ++j) {
            h = (h * 65599 + quantize(component(bs[i].p, j))) % 2147483647;
        }
    }
    printf("%" PRId64 ":%" PRId64 ":%" PRId64 "\\n", h,
           quantize(energy(bs, n, false)), quantize(energy(bs, n, true)));
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    if (strcmp(argv[1], "pyramid") == 0) run(0);
    else if (strcmp(argv[1], "grains") == 0) run(1);
    else if (strcmp(argv[1], "chain") == 0) run(2);
    else return 2;
    return 0;
}
''',
'go':'''func quantize(a float64) int { return 1000000000 + int(a * 1e6) }

func checksum(bs []Body, n int) {
    h := 17
    for i := 0; i < n; i++ {
        for j := 0; j < 3; j++ {
            h = (h * 65599 + quantize(component(bs[i].p, j))) % 2147483647
        }
    }
    fmt.Printf("%d:%d:%d\\n", h, quantize(energy(bs, n, false)), quantize(energy(bs, n, true)))
}

func main() {
    if len(os.Args) != 2 { os.Exit(2) }
    switch os.Args[1] {
    case "pyramid": run(0)
    case "grains": run(1)
    case "chain": run(2)
    default: os.Exit(2)
    }
}
''',
'rs':'''fn quantize(a: f64) -> i64 { 1000000000 + ((a * 1e6) as i64) }

fn checksum(bs: &mut [Body], n: i64) {
    let mut h = 17i64;
    for i in 0..n as usize {
        for j in 0..3 { h = (h * 65599 + quantize(component(bs[i].p, j))) % 2147483647; }
    }
    println!("{}:{}:{}", h, quantize(energy(bs, n, false)), quantize(energy(bs, n, true)));
}

fn main() {
    match std::env::args().nth(1).as_deref() {
        Some("pyramid") => run(0),
        Some("grains") => run(1),
        Some("chain") => run(2),
        _ => std::process::exit(2),
    }
}
''',
'js':'''function quantize(a) { return 1000000000 + Math.trunc(a * 1e6); }

function checksum(bs, n) {
    let h = 17;
    for (let i = 0; i < n; ++i) {
        for (let j = 0; j < 3; ++j) {
            h = (h * 65599 + quantize(component(bs[i].p, j))) % 2147483647;
        }
    }
    console.log(`${h}:${quantize(energy(bs, n, false))}:${quantize(energy(bs, n, true))}`);
}

const scene = ["pyramid", "grains", "chain"].indexOf(process.argv[2]);
if (scene < 0) process.exit(2);
run(scene);
''',
}
for lang in ('c','go','rs','js'):
    o=Emit(lang); out=o.out
    out('// Generated fixture reference from scene.py. Do not edit; run.aln checks every arm.')
    out(heads[lang])
    for k,fields in classes.items():
        if lang=='js':
            names=', '.join(f for f,t in fields)
            out(f'function {k}({names}) {{ return {{ {names} }}; }}')
        else:
            if lang=='c': out('typedef struct {')
            if lang=='go': out(f'type {k} struct {{')
            if lang=='rs': out(f'#[derive(Clone, Copy, Default)]\nstruct {k} {{')
            for f,t in fields:
                ct=typ(t,lang)
                out('    '+{'c':f'{ct} {f};','go':f'{f} {ct}','rs':f'{f}: {ct},'}[lang])
            out(f'}} {k};' if lang=='c' else '}')
        out('')
    if lang=='c':out('static void checksum(Body *bs, int64_t n);\n')
    for f in funcs:o.function(f)
    out(ends[lang])
    (out_dir / f"scene.{lang}").write_text("\n".join(o.lines))
