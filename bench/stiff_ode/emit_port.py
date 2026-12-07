"""Mechanical ports of the typed numerical kernels in baseline.py (benchmark-only tooling)."""
import ast
import json
import sys
from pathlib import Path

TYPE = {
    "c": {"int": "int", "float": "double", "bool": "bool", "str": "const char *", "None": "void", "V": "double", "P": "int"},
    "rs": {"int": "isize", "float": "f64", "bool": "bool", "str": "&str", "None": "()", "V": "f64", "P": "isize"},
    "go": {"int": "int", "float": "float64", "bool": "bool", "str": "string", "None": "", "V": "float64", "P": "int"},
}
RO = {"copy": {"src"}, "rhs": {"y"}, "jac": {"y", "fy"}, "magnitude": {"a"}, "solve": {"a", "piv"},
      "norm": {"e", "y", "yn"}, "stages": {"w", "wc"}, "radau_correct": {"y", "ar", "ac", "pr", "pc"},
      "constraint_ok": {"y", "j"}, "rescale": {"d"}, "bdf_correct": {"psi", "factors", "piv"}, "integrate": {"old"}}
SYMBOL = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.FloorDiv: "/", ast.Mod: "%", ast.Eq: "==",
          ast.NotEq: "!=", ast.Lt: "<", ast.Gt: ">", ast.LtE: "<=", ast.GtE: ">=", ast.And: "&&", ast.Or: "||",
          ast.USub: "-", ast.Not: "!"}


def annotation(node):
    return node.id if isinstance(node, ast.Name) else "None"


class Port:
    def __init__(self, dialect, functions):
        self.lang = dialect
        self.functions = functions
        self.temporary = 0

    def name(self, name):
        if name == "copy" and self.lang == "go":
            return "copyLanes"
        if name == "init" and self.lang == "go":
            return "initial"
        if name == "_":
            return "_rep" if self.lang == "rs" else "rep"
        return name

    def kind(self, n):
        if isinstance(n, ast.Name):
            return self.locals[n.id]
        if isinstance(n, ast.Constant):
            return type(n.value).__name__
        if isinstance(n, ast.Subscript):
            return "float" if self.kind(n.value) == "V" else "int"
        if isinstance(n, ast.IfExp):
            return self.kind(n.body)
        if isinstance(n, ast.Call):
            f = n.func.id
            if f in {"int", "float"}:
                return f
            if f in {"min", "max", "abs"}:
                return self.kind(n.args[0])
            if f in {"sqrt", "pow"}:
                return "float"
            if f == "isfinite":
                return "bool"
            return annotation(self.functions[f].returns)
        if isinstance(n, ast.UnaryOp):
            return "bool" if isinstance(n.op, ast.Not) else self.kind(n.operand)
        if isinstance(n, ast.BinOp):
            return "float" if "float" in {self.kind(n.left), self.kind(n.right)} else "int"
        if isinstance(n, (ast.Compare, ast.BoolOp)):
            return "bool"
        raise ValueError(ast.dump(n))

    def expr(self, n):
        d = self.lang
        expr = self.expr
        if isinstance(n, ast.Name):
            return self.name(n.id)
        if isinstance(n, ast.Constant):
            v = n.value
            if isinstance(v, str):
                return json.dumps(v)
            return repr(v).lower() if isinstance(v, bool) else repr(v)
        if isinstance(n, ast.Subscript):
            index = expr(n.slice)
            return f"{expr(n.value)}[{f'({index}) as usize' if d == 'rs' else index}]"
        if isinstance(n, ast.BinOp):
            value = f"({expr(n.left)} {SYMBOL[type(n.op)]} {expr(n.right)})"
            return f"Math.trunc({value})" if d == "js" and isinstance(n.op, ast.FloorDiv) else value
        if isinstance(n, ast.UnaryOp):
            return f"({SYMBOL[type(n.op)]}{expr(n.operand)})"
        if isinstance(n, ast.BoolOp):
            return "(" + f" {SYMBOL[type(n.op)]} ".join(map(expr, n.values)) + ")"
        if isinstance(n, ast.Compare):
            assert len(n.ops) == 1
            return f"({expr(n.left)} {SYMBOL[type(n.ops[0])]} {expr(n.comparators[0])})"
        if isinstance(n, ast.IfExp):
            a, b, c = expr(n.test), expr(n.body), expr(n.orelse)
            if d == "rs":
                return f"(if {a} {{ {b} }} else {{ {c} }})"
            if d == "go":
                return f"func() {TYPE[d][self.kind(n)]} {{ if {a} {{ return {b} }}; return {c} }}()"
            return f"({a} ? {b} : {c})"
        if isinstance(n, ast.Call):
            f = n.func.id
            a = [expr(x) for x in n.args]
            if f in {"float", "int"}:
                if d == "rs":
                    return f"({a[0]} as {TYPE[d][f]})"
                if d == "go":
                    return f"{TYPE[d][f]}({a[0]})"
                if d == "c":
                    return f"(({TYPE[d][f]}) {a[0]})"
                return f"Math.trunc({a[0]})" if f == "int" else a[0]
            if f in {"max", "min", "abs", "sqrt", "pow", "isfinite"}:
                if d == "rs":
                    if f in {"max", "min"} and self.kind(n) == "int":
                        return f"std::cmp::{f}({', '.join(a)})"
                    f0 = "powf" if f == "pow" else "is_finite" if f == "isfinite" else f
                    return f"({a[0]} as f64).{f0}({', '.join(a[1:])})"
                if d == "go":
                    f = {"abs": "math.Abs", "sqrt": "math.Sqrt", "pow": "math.Pow", "isfinite": "finite"}.get(f, f)
                if d == "c" and f == "abs":
                    f = "fabs"
                if d == "js":
                    f = "Number.isFinite" if f == "isfinite" else f"Math.{f}"
                return f"{f}({', '.join(a)})"
            if d == "rs" and f in self.functions:
                args = self.functions[f].args.args
                ro = RO.get(f, set())
                pre = []
                for i, arg in enumerate(args):
                    arg_kind = annotation(arg.annotation)
                    val = n.args[i]
                    if arg_kind in {"V", "P"}:
                        if val.id not in self.args:
                            a[i] = ("&" if arg.arg in ro else "&mut ") + a[i]
                    elif any(isinstance(node, ast.Subscript) for node in ast.walk(val)):
                        self.temporary += 1
                        name = f"arg_{self.temporary}"
                        pre.append(f"let {name} = {a[i]}; ")
                        a[i] = name
                call = f"{self.name(f)}({', '.join(a)})"
                return "{ " + "".join(pre) + call + " }" if pre else call
            return f"{self.name(f)}({', '.join(a)})"
        raise ValueError(ast.dump(n))

    def block(self, statements, depth=1):
        d = self.lang
        out = []
        p = "    " * depth
        for s in statements:
            exp = self.expr
            if isinstance(s, ast.AnnAssign):
                kind = annotation(s.annotation)
                var = self.name(s.target.id)
                self.locals[s.target.id] = kind
                if kind in {"V", "P"}:
                    assert isinstance(s.value, ast.Call) and s.value.func.id in {"zeros", "izeros"}
                    n = exp(s.value.args[0])
                    if d == "c":
                        line = f"{TYPE[d][kind]} {var}[{n}]; memset({var}, 0, sizeof({var}));"
                    elif d == "go":
                        line = f"{var} := make([]{TYPE[d][kind]}, {n})"
                    elif d == "rs":
                        line = f"let mut {var} = vec![{'0.0' if kind == 'V' else '0'}; ({n}) as usize];"
                    else:
                        line = f"let {var} = new {'Float64Array' if kind == 'V' else 'Int32Array'}({n});"
                else:
                    v = exp(s.value)
                    if d == "c":
                        line = f"{TYPE[d][kind]} {var} = {v};"
                    elif d == "go":
                        line = f"var {var} {TYPE[d][kind]} = {v}"
                    elif d == "rs":
                        line = f"let mut {var}: {TYPE[d][kind]} = {v};"
                    else:
                        line = f"let {var} = {v};"
                out.append(p + line)
                continue
            if isinstance(s, ast.Assign):
                assert len(s.targets) == 1
                line = f"{exp(s.targets[0])} = {exp(s.value)}"
            elif isinstance(s, ast.Expr):
                line = exp(s.value)
            elif isinstance(s, ast.Return):
                line = "return" + (" " + exp(s.value) if s.value is not None else "")
            elif isinstance(s, ast.Continue):
                line = "continue"
            elif isinstance(s, (ast.If, ast.While)):
                test = exp(s.test)
                cond = f"({test})" if d in {"c", "js"} and not test.startswith("(") else test
                out.append(p + ("if " if isinstance(s, ast.If) else "while " if d != "go" else "for ") + cond + " {")
                out.extend(self.block(s.body, depth + 1))
                if s.orelse:
                    out.append(p + "} else {")
                    out.extend(self.block(s.orelse, depth + 1))
                out.append(p + "}")
                continue
            elif isinstance(s, ast.For):
                args = s.iter.args
                start, end, step = (["0", exp(args[0]), "1"] if len(args) == 1 else
                                    [exp(args[0]), exp(args[1]), "1" if len(args) == 2 else ast.unparse(args[2])])
                var = self.name(s.target.id)
                self.locals[s.target.id] = "int"
                cmp = ">" if step.startswith("-") else "<"
                if d == "rs":
                    self.temporary += 1
                    it = f"iter_{self.temporary}"
                    out.extend([p + f"let mut {it} = {start};", p + f"while {it} {cmp} {end} {{",
                                p + f"    let {var} = {it};", p + f"    {it} += {step};"])
                elif d == "go":
                    out.append(p + f"for {var} := {start}; {var} {cmp} {end}; {var} += {step} {{")
                else:
                    out.append(p + f"for ({'int' if d == 'c' else 'let'} {var} = {start}; {var} {cmp} {end}; {var} += {step}) {{")
                out.extend(self.block(s.body, depth + 1))
                out.append(p + "}")
                continue
            else:
                raise ValueError(ast.dump(s))
            out.append(p + line + ("" if d == "go" else ";"))
        return out

    def function(self, f):
        d = self.lang
        self.args = {a.arg for a in f.args.args}
        self.locals = {a.arg: annotation(a.annotation) for a in f.args.args}
        bare = self.name(f.name)
        ret = annotation(f.returns)
        args = []
        for a, kind in self.locals.items():
            ro = a in RO.get(f.name, set())
            name = self.name(a)
            if d == "js":
                args.append(name)
            elif d == "c":
                term = TYPE[d][kind]
                args.append(f"{'const ' if ro else ''}{term} *{name}" if kind in {"V", "P"} else f"{term} {name}")
            elif d == "rs":
                term = TYPE[d][kind]
                if kind in {"V", "P"}:
                    term = f"&{'mut ' if not ro else ''}[{term}]"
                args.append(f"{name}: {term}")
            else:
                term = TYPE[d][kind]
                args.append(f"{name} {'[]' if kind in {'V','P'} else ''}{term}")
        names = ", ".join(args)
        sig = {"c": f"static {TYPE['c'][ret]} {bare}({names})", "rs": f"fn {bare}({names}) -> {TYPE['rs'][ret]}",
               "go": f"func {bare}({names}) {TYPE['go'][ret]}", "js": f"function {bare}({names})"}[d]
        return "\n".join([sig.rstrip() + " {", *self.block(f.body), "}", ""])


PRE = {
    "c": """#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define min(a,b) ((a) < (b) ? (a) : (b))
#define max(a,b) ((a) > (b) ? (a) : (b))
static void die(const char *msg) { fputs(msg, stderr); abort(); }
""",
    "rs": """#![allow(unused_mut, unused_parens)]
use std::time::Instant;
fn die(msg: &str) -> ! { panic!(\"{}\", msg); }
""",
    "go": """package main

import ("fmt"; "math"; "os"; "time")

func die(msg string) { panic(msg) }
func finite(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x, 0) }
""",
    "js": """'use strict';
function die(msg) { throw new Error(msg); }
""",
}
POST = {
    "c": """static uint64_t clock_ns(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) die("clock_gettime");
    return (uint64_t)ts.tv_sec * 1000000000u + (uint64_t)ts.tv_nsec;
}
int main(int argc, char **argv) {
    const char *names[] = {"vdp", "robertson", "brusselator", "akzo50"};
    const int sizes[] = {2, 3, 256, 6};
    int work = 0;
    if (argc != 2) die("expected one workload");
    while (work < 4 && strcmp(names[work], argv[1]) != 0) ++work;
    if (work == 4) die("unknown workload");
    int n = sizes[work];
    double old[256] = {0}, y[256] = {0};
    init(work, old, n);
    copy(n, y, old);
    uint64_t start = clock_ns();
    int steps = integrate(work, old, y, n);
    uint64_t ns = clock_ns() - start;
    uint32_t h = 2166136261u;
    for (int i = 0; i < n; ++i) {
        if (!isfinite(y[i])) die("nonfinite answer");
        uint32_t q = (uint32_t)(int32_t)(y[i] * 1.0e5 + (y[i] < 0 ? -0.5 : 0.5));
        for (int b = 0; b < 4; ++b) { h = (h ^ (q & 255u)) * 16777619u; q >>= 8; }
    }
    printf("CHECK %u %d %llu\\n", h, steps, (unsigned long long)ns);
    return 0;
}
""",
    "rs": """fn main() {
    let arg = std::env::args().nth(1).expect("expected a workload");
    let work = ["vdp", "robertson", "brusselator", "akzo50"].iter().position(|x| *x == arg).expect("unknown workload");
    let n = [2, 3, 256, 6][work];
    let mut old = vec![0.0; n];
    let mut y = vec![0.0; n];
    init(work as isize, &mut old, n as isize);
    y.copy_from_slice(&old);
    let start = Instant::now();
    let steps = integrate(work as isize, &old, &mut y, n as isize);
    let ns = start.elapsed().as_nanos();
    let mut h: u32 = 2166136261;
    for v in y {
        assert!(v.is_finite());
        let mut q = (v * 1.0e5 + if v < 0.0 { -0.5 } else { 0.5 }) as i32 as u32;
        for _ in 0..4 { h = (h ^ (q & 255)).wrapping_mul(16777619); q >>= 8; }
    }
    println!("CHECK {} {} {}", h, steps, ns);
}
""",
    "go": """func main() {
    if len(os.Args) != 2 { die("expected one workload") }
    work := -1
    for i, name := range []string{"vdp", "robertson", "brusselator", "akzo50"} {
        if name == os.Args[1] { work = i }
    }
    if work < 0 { die("unknown workload") }
    n := []int{2, 3, 256, 6}[work]
    old, y := make([]float64, n), make([]float64, n)
    initial(work, old, n)
    copy(y, old)
    start := time.Now()
    steps := integrate(work, old, y, n)
    elapsed := time.Since(start).Nanoseconds()
    h := uint32(2166136261)
    for _, v := range y {
        if !finite(v) { die("nonfinite answer") }
        shift := 0.5
        if v < 0 { shift = -0.5 }
        q := uint32(int32(v*1e5 + shift))
        for b := 0; b < 4; b++ { h = (h ^ (q & 255)) * 16777619; q >>= 8 }
    }
    fmt.Printf("CHECK %d %d %d\\n", h, steps, elapsed)
}
""",
    "js": """const work = ['vdp', 'robertson', 'brusselator', 'akzo50'].indexOf(process.argv[2]);
if (work === -1) die('unknown workload');
const n = [2, 3, 256, 6][work];
const old = new Float64Array(n), y = new Float64Array(n);
init(work, old, n);
for (let i = 0; i < 4; i++) { y.set(old); integrate(work, old, y, n); }
y.set(old);
const start = process.hrtime.bigint();
const steps = integrate(work, old, y, n);
const ns = process.hrtime.bigint() - start;
let hash = 2166136261;
for (const v of y) {
    if (!Number.isFinite(v)) die('nonfinite answer');
    let q = Math.trunc(v * 1e5 + (v < 0 ? -0.5 : 0.5));
    for (let b = 0; b < 4; b++) { hash = Math.imul(hash ^ (q & 255), 16777619); q >>>= 8; }
}
console.log(`CHECK ${hash >>> 0} ${steps} ${ns}`);
""",
}


def main():
    path = Path(__file__).with_name("baseline.py")
    funcs = {f.name: f for f in ast.parse(path.read_text()).body if isinstance(f, ast.FunctionDef)}
    selected = {name: fn for name, fn in funcs.items() if name not in {"zeros", "izeros", "die", "run"}}
    target = sys.argv[1]
    port = Port(target, funcs)
    sys.stdout.write("// Generated numerical kernels from baseline.py by emit_port.py.\n" + PRE[target] + "\n"
                     + "\n".join(port.function(f) for f in selected.values()) + "\n" + POST[target])


if __name__ == "__main__":
    main()
