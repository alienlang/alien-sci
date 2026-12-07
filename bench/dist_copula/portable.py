"""Emit dependency-free native comparison arms for the typed scalar benchmark subset.

Alien is the algorithm source. Translate only b_* definitions, with typed arithmetic,
packed f64 reads, let/if and direct tail loops. Fail on any unsupported form rather
than silently replacing it. Each arm times its own native loops on the same fixture.
"""
import re
import sys
from pathlib import Path
from math import erfc, log, sqrt
from statistics import NormalDist

import numpy as np


AST_OPS = {f"{kind}{op}": op for kind in ("fx", "f64") for op in "+-*/<>="}
TYPE = {
    "c": {"f64": "double", "i64": "int64_t", "f64-vec": "const double *", "bool": "bool"},
    "rs": {"f64": "f64", "i64": "i64", "f64-vec": "&[f64]", "bool": "bool"},
    "go": {"f64": "float64", "i64": "int64", "f64-vec": "[]float64", "bool": "bool"},
}
MATH = {
    "m/exp": ("exp", "exp", "Exp", "exp", "exp"),
    "m/log": ("log", "ln", "Log", "log", "log"),
    "q/log1p": ("log1p", "ln_1p", "Log1p", "log1p", "log1p"),
    "f64sqrt": ("sqrt", "sqrt", "Sqrt", "sqrt", "sqrt"),
    "q/min-f": ("fmin", "min", "min_f", "min", "min"),
    "q/max-f": ("fmax", "max", "max_f", "max", "max"),
    "q/clamp-f": ("clamp_f", "clamp", "clamp_f", "clamp_f", "clamp_f"),
}
LANGS = ("c", "rs", "go", "js", "py")


def forms(text):
    """Read the simple benchmark subtree; strings only occur in untimed Alien main."""
    stack = [[]]
    for x in re.findall(r';[^\n]*|"(?:[^"\\]|\\.)*"|[()]|[^\s();]+', text):
        if x.startswith(";"):
            continue
        if x == "(":
            stack[-1].append([])
            stack.append(stack[-1][-1])
        elif x == ")":
            stack.pop()
        else:
            stack[-1].append(x)
    assert len(stack) == 1
    return {x[1]: x for x in stack[0] if x[0] == "def-" and x[1].startswith("b_")}


def normalized(x):
    if isinstance(x, str) or x[0] != "cond":
        return x
    y = x[-1]
    assert len(y) == 2 and y[0] in ("t", "else", "otherwise")
    acc = y[1]
    for test, arm in reversed(x[1:-1]):
        acc = ["if", test, arm, acc]
    return acc


class Emit:
    """Straight-line typed expression emission and constant-space direct-tail lowering."""

    def __init__(self, lang, definitions):
        self.lang = lang
        self.defs = definitions
        self.ty = TYPE.get(lang, {})

    def typename(self, x, env):
        x = normalized(x)
        if isinstance(x, str):
            if x in env:
                return env[x]
            if x in ("t", "nil"):
                return "bool"
            return "f64" if re.search(r"[.e]", x) else "i64"
        fn, *args = x
        if fn == "if":
            return self.typename(args[1], env)
        if fn in self.defs:
            return self.defs[fn][4]
        if fn in AST_OPS and AST_OPS[fn] in "<>=":
            return "bool"
        return "i64" if fn.startswith("fx") else "f64"

    def decl(self, name, ty, rhs):
        if self.lang == "c":
            return f"{self.ty[ty]} {name} = {rhs};"
        if self.lang == "rs":
            return f"let {name}: {self.ty[ty]} = {rhs};"
        if self.lang == "go":
            return f"var {name} {self.ty[ty]} = {rhs}"
        if self.lang == "js":
            return f"const {name} = {rhs};"
        return f"{name} = {rhs}"

    def expr(self, x, env):
        x = normalized(x)
        if isinstance(x, str):
            if x in env:
                return f"v_{x}"
            if x in ("t", "nil"):
                return str(x == "t") if self.lang == "py" else str(x == "t").lower()
            if not re.fullmatch(r"-?\d+(\.\d*)?(e[+-]?\d+)?", x):
                raise ValueError(f"unsupported atom {x}")
            return x
        fn, *args = x
        aa = [self.expr(a, env) for a in args]
        if fn in AST_OPS:
            op = AST_OPS[fn]
            if op == "=":
                op = "===" if self.lang == "js" else "=="
            return f"({aa[0]} {op} {aa[1]})"
        if fn in ("at", "f64-vec-ref"):
            i = f"({aa[1]}) as usize" if self.lang == "rs" else aa[1]
            return f"{aa[0]}[{i}]"
        if fn == "f64":
            return {
                "c": f"((double)({aa[0]}))", "rs": f"(({aa[0]}) as f64)",
                "go": f"float64({aa[0]})", "js": aa[0], "py": f"float({aa[0]})",
            }[self.lang]
        if fn in self.defs:
            return f"{fn}({', '.join(aa)})"
        if fn == "if":
            a, b, c = aa
            if self.lang == "py":
                return f"({b} if {a} else {c})"
            if self.lang == "rs":
                return f"(if {a} {{{b}}} else {{{c}}})"
            if self.lang == "go":
                ty = self.ty[self.typename(x, env)]
                return f"(func() {ty} {{ if {a} {{ return {b} }}; return {c} }})()"
            return f"({a} ? {b} : {c})"
        if fn in MATH:
            name = MATH[fn][LANGS.index(self.lang)]
            if self.lang == "rs":
                return f"({aa[0]}).{name}({', '.join(aa[1:])})"
            if self.lang == "go" and name not in ("min_f", "max_f", "clamp_f"):
                name = "math." + name
            if self.lang == "js" and name != "clamp_f":
                name = "Math." + name
            return f"{name}({', '.join(aa)})"
        raise ValueError(f"unsupported expression {x}")

    def body(self, x, env, fn, params):
        x = normalized(x)
        py = self.lang == "py"
        end = ";" if self.lang in ("c", "rs", "js") else ""
        if isinstance(x, list) and x[0] in ("let", "let*"):
            _, bindings, value = x
            new = env.copy()
            out = []
            for k, v in bindings:
                t = self.typename(v, new)
                out.append(self.decl(f"v_{k}", t, self.expr(v, new)))
                new[k] = t
            return out + self.body(value, new, fn, params)
        if isinstance(x, list) and x[0] == "if":
            _, test, yes, no = x
            test = self.expr(test, env)
            aa = self.body(yes, env, fn, params)
            bb = self.body(no, env, fn, params)
            if py:
                return [f"if {test}:", *indent(aa), "else:", *indent(bb)]
            guard = test if test.startswith("(") and test.endswith(")") else f"({test})"
            return [f"if {guard} {{", *indent(aa), "} else {", *indent(bb), "}"]
        if isinstance(x, list) and x[0] == fn:
            changed = [(k, t, self.expr(v, env)) for (k, t), v in zip(params, x[1:]) if k != v]
            return ([self.decl(f"next_{k}", t, v) for k, t, v in changed]
                    + [f"v_{k} = next_{k}{end}" for k, _, _ in changed] + ["continue" + end])
        return [f"return {self.expr(x, env)}{end}"]

    def head(self, fn, params, rt, prototype=False):
        if self.lang == "c":
            return f"static {self.ty[rt]} {fn}({', '.join(f'{self.ty[t]} v_{k}' for k, t in params)})"
        if self.lang == "rs":
            return f"fn {fn}({', '.join(f'mut v_{k}: {self.ty[t]}' for k, t in params)}) -> {self.ty[rt]}"
        if self.lang == "go":
            return f"func {fn}({', '.join(f'v_{k} {self.ty[t]}' for k, t in params)}) {self.ty[rt]}"
        args = ", ".join(f"v_{k}" for k, _ in params)
        return f"{'def' if self.lang == 'py' else 'function'} {fn}({args})"

    def emit(self):
        out = PREFIX[self.lang].splitlines()
        if self.lang == "c":
            out += [self.head(n, f[2], f[4], True) + ";" for n, f in self.defs.items() if n != "b_trunc"]
        for name, form in self.defs.items():
            if name == "b_trunc":
                continue
            _, _, params, arrow, rt, expr = form
            assert arrow == "->"
            body = self.body(expr, dict(params), name, params)
            has_tail = any(s.strip().startswith("continue") for s in body)
            head = self.head(name, params, rt)
            if self.lang == "py":
                if has_tail:
                    body = ["while True:", *indent(body)]
                out += [head + ":", *indent(body), ""]
            else:
                if has_tail:
                    loop = {"rs": "loop", "go": "for", "js": "while (true)", "c": "for (;;)"}[self.lang]
                    body = [loop + " {", *indent(body), "}"]
                out += [head + " {", *indent(body), "}", ""]
        out += SUFFIX[self.lang].splitlines()
        return "\n".join(out) + "\n"


def indent(lines):
    return ["    " + x for x in lines]


PREFIX = {
    "c": '''#define _POSIX_C_SOURCE 200809L
#include <stdbool.h>
#include <stdint.h>
#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static int64_t b_trunc(double x) { return (int64_t)x; }
static double clamp_f(double x, double a, double b) { return fmin(fmax(x,a),b); }
''',
    "rs": '''#![allow(unused_mut, unused_parens)]
fn b_trunc(x: f64) -> i64 { x as i64 }
''',
    "go": '''package main
import ("math"; "fmt"; "encoding/binary"; "os"; "time")
func b_trunc(x float64) int64 { return int64(x) }
func min_f(a, b float64) float64 { if a < b { return a }; return b }
func max_f(a, b float64) float64 { if a > b { return a }; return b }
func clamp_f(x, a, b float64) float64 { if !(x > a) { return a }; if x > b { return b }; return x }
''',
    "js": '''const fs = require('fs');
function b_trunc(x) { return Math.trunc(x); }
function clamp_f(x,a,b) { return Math.min(Math.max(x,a),b); }
''',
    "py": '''import sys
from math import exp, log, log1p, sqrt
from time import perf_counter_ns
import numpy as np
b_trunc = int
def clamp_f(x,a,b):
    return min(max(x,a),b)
''',
}

SUFFIX = {
    "c": '''static int64_t tick(void) {
    struct timespec t;
    if (clock_gettime(CLOCK_MONOTONIC, &t) != 0) abort();
    return ((int64_t)t.tv_sec)*INT64_C(1000000000) + t.tv_nsec;
}
int main(int argc, char **argv) {
    if (argc != 2) return 2;
    FILE *f = fopen(argv[1], "rb");
    if (!f) return 2;
    double *a = malloc(726097 * sizeof *a);
    if (!a) { fclose(f); return 2; }
    if (fread(a, sizeof *a, 726097, f) != 726097 || fgetc(f) != EOF || ferror(f)) {
        fclose(f); free(a); return 2;
    }
    if (fclose(f) != 0) { free(a); return 2; }
    int64_t s = tick(), x = b_boxes(a,0,0), t = tick();
    int64_t y = b_copulas(a), u = tick(), z = b_extremes(a), v = tick();
    printf("%" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 "\\n",t-s,u-t,v-u,x,y,z);
    free(a);
    return 0;
}
''',
    "rs": '''fn main() {
    let raw = std::fs::read(std::env::args().nth(1).expect("fixture path")).unwrap();
    assert_eq!(raw.len(), 5808776);
    let a: Vec<f64> = raw.chunks_exact(8).map(|x| f64::from_le_bytes(x.try_into().unwrap())).collect();
    let s = std::time::Instant::now();
    let x = b_boxes(&a,0,0); let t = s.elapsed().as_nanos();
    let y = b_copulas(&a); let u = s.elapsed().as_nanos();
    let z = b_extremes(&a); let v = s.elapsed().as_nanos();
    println!("{} {} {} {} {} {}",t,u-t,v-u,x,y,z);
}
''',
    "go": '''func main() {
    raw, err := os.ReadFile(os.Args[1]); if err != nil || len(raw) != 5808776 { panic("bad fixture") }
    a := make([]float64, 726097)
    for i := range a { a[i] = math.Float64frombits(binary.LittleEndian.Uint64(raw[i*8:])) }
    s := time.Now(); x := b_boxes(a,0,0); t := time.Since(s).Nanoseconds()
    y := b_copulas(a); u := time.Since(s).Nanoseconds()
    z := b_extremes(a); v := time.Since(s).Nanoseconds()
    fmt.Println(t,u-t,v-u,x,y,z)
}
''',
    "js": '''const raw = fs.readFileSync(process.argv[2]);
if (raw.length !== 5808776) throw Error('bad fixture');
const a = new Float64Array(raw.buffer.slice(raw.byteOffset,raw.byteOffset+raw.byteLength));
// Exercise all code paths before collecting any timings from the JIT.
const warm = [b_boxes(a,0,0), b_copulas(a), b_extremes(a)];
const s = process.hrtime.bigint(); const x = b_boxes(a,0,0); const t = process.hrtime.bigint();
const y = b_copulas(a); const u = process.hrtime.bigint();
const z = b_extremes(a); const v = process.hrtime.bigint();
if (x !== warm[0] || y !== warm[1] || z !== warm[2]) throw Error('warm-up changed result');
console.log([t-s,u-t,v-u,x,y,z].join(' '));
''',
    "py": '''a = memoryview(np.fromfile(sys.argv[1], dtype='<f8'))
assert len(a) == 726097
s = perf_counter_ns(); x = b_boxes(a,0,0); t = perf_counter_ns()
y = b_copulas(a); u = perf_counter_ns()
z = b_extremes(a); v = perf_counter_ns()
print(t-s,u-t,v-u,x,y,z)
''',
}


def sobol(dim, seed):
    """The first seven Joe-Kuo columns, 4 independent shifts of 2048 rows."""
    data = [(1,0,1), (2,1,1,3), (3,1,1,3,1), (3,2,1,1,1), (4,1,1,1,3,3), (4,4,1,3,5,13)]
    cols = [[1 << (31-k) for k in range(32)]]
    for s, a, *m in data[:dim-1]:
        v = [x << (31-k) for k, x in enumerate(m)]
        for k in range(s, 32):
            w = v[k-s] ^ (v[k-s] >> s)
            for j in range(1, s):
                if a & (1 << (s-1-j)):
                    w ^= v[k-j]
            v.append(w)
        cols.append(v)
    out = []
    rng = np.random.default_rng(seed)
    for mask in rng.integers(0, 2**32, size=(4,dim), dtype=np.uint32):
        state = [int(x) for x in mask]
        for i in range(2048):
            out.extend((x+0.5)/2**32 for x in state)
            bit = (i ^ (i+1)).bit_length()-1
            state = [x ^ v[bit] for x, v in zip(state,cols)]
    return out


def fixture(out):
    """Build one common little-endian f64 slab, without timing the transforms."""
    nd = NormalDist()
    cdf = [0.5*erfc(-(i/2048.0-8.0)/sqrt(2.0)) for i in range(32769)]
    ppf = [nd.inv_cdf(max(2**-40, 0.5*(i/32768.0)**2)) for i in range(32769)]
    corr = 0.39 * np.ones((8,8)) + 0.61 * np.eye(8)
    l = np.linalg.cholesky(corr)
    boxes = []
    for i in range(200):
        lo = [-1.32-((13*i+17*j)%106)/180 for j in range(8)]
        hi = [0.31+((29*i+11*j)%133)/175 for j in range(8)]
        order = sorted(range(8), key=lambda j: nd.cdf(hi[j])-nd.cdf(lo[j]))
        boxes.extend(lo[j] for j in order)
        boxes.extend(hi[j] for j in order)
    rng = np.random.default_rng(22943)
    x, w = rng.standard_normal((2,100000))
    y = 0.52*x+sqrt(1-0.52**2)*w
    u = np.array([-log(0.5*erfc(-z/sqrt(2))) for z in x])
    v = np.array([-log(0.5*erfc(-z/sqrt(2))) for z in y])
    gev = 0.20+0.85*np.expm1(-0.15*np.log(-np.log(rng.random(100000))))/0.15
    gpd = 1.10*np.expm1(-0.20*np.log1p(-rng.random(100000)))/0.20
    slab = np.concatenate((cdf,ppf,l.diagonal(),l[range(1,8),range(7)],boxes,sobol(7,7109),u,v,x,y,gev,gpd))
    assert len(slab) == 726097
    np.asarray(slab, dtype='<f8').tofile(out)


def main():
    out = Path(sys.argv[1])
    out.mkdir(exist_ok=True, parents=True)
    source = Path(__file__).with_name("alien_arm.aln")
    program = forms(source.read_text())
    for lang in LANGS:
        (out / f"baseline.{lang}").write_text(Emit(lang, program).emit())
    fixture(out / "fixture.f64")


if __name__ == "__main__":
    main()
