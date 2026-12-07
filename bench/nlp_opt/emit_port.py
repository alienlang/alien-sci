"""Mechanical ports of the typed numerical code in baseline.py (benchmark-only tooling).

Supported subset: functions with annotated int/float/bool/V/P parameters, annotated locals, arrays only from
zeros/izeros, if/elif/else, while, for-range, break, continue and return. A parameter array is read-only (const in C,
shared slice in Rust) when the function never writes it and only passes it to read-only parameters.
"""
import ast
import json
import sys
from pathlib import Path

TYPE = {
    "c": {"int": "int", "float": "double", "bool": "bool", "None": "void", "V": "double", "P": "int"},
    "rs": {"int": "isize", "float": "f64", "bool": "bool", "None": "()", "V": "f64", "P": "isize"},
    "go": {"int": "int", "float": "float64", "bool": "bool", "None": "", "V": "float64", "P": "int"},
}
SYMBOL = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.FloorDiv: "/", ast.Mod: "%", ast.Eq: "==",
          ast.NotEq: "!=", ast.Lt: "<", ast.Gt: ">", ast.LtE: "<=", ast.GtE: ">=", ast.And: "&&", ast.Or: "||",
          ast.USub: "-", ast.Not: "!", ast.BitAnd: "&", ast.BitXor: "^", ast.RShift: ">>"}
MATH = {"sqrt", "sin", "cos", "log", "exp", "isfinite"}
SKIP = {"zeros", "izeros", "die", "main", "hash_word", "quantize", "run"}
INF = {"c": "INFINITY", "rs": "f64::INFINITY", "go": "math.Inf(1)", "js": "Infinity"}


def annotation(node):
    return node.id if isinstance(node, ast.Name) else "None"


def array_params(f):
    return [a.arg for a in f.args.args if annotation(a.annotation) in {"V", "P"}]


def read_only(functions):
    """Fixed point: an array parameter is writable if subscript-assigned or passed to a writable parameter."""
    writable = {name: set() for name in functions}
    changed = True
    while changed:
        changed = False
        for name, f in functions.items():
            params = set(array_params(f))
            for node in ast.walk(f):
                hit = set()
                if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Subscript):
                    target = node.targets[0].value
                    if isinstance(target, ast.Name):
                        hit.add(target.id)
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id in functions:
                    callee = functions[node.func.id]
                    for arg, val in zip(callee.args.args, node.args):
                        if arg.arg in writable[node.func.id] and isinstance(val, ast.Name):
                            hit.add(val.id)
                for v in hit & params:
                    if v not in writable[name]:
                        writable[name].add(v)
                        changed = True
    return {name: set(array_params(f)) - writable[name] for name, f in functions.items()}


class Port:
    def __init__(self, dialect, functions, ro):
        self.lang = dialect
        self.functions = functions
        self.ro = ro
        self.temporary = 0
        self.prototypes = []

    def name(self, name):
        return name

    def kind(self, n):
        if isinstance(n, ast.Name):
            return "float" if n.id == "INF" else self.locals[n.id]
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
            if f in {"abs"}:
                return self.kind(n.args[0])
            if f in MATH:
                return "bool" if f == "isfinite" else "float"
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
            return INF[d] if n.id == "INF" else self.name(n.id)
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
            return self.call(n)
        raise ValueError(ast.dump(n))

    def call(self, n):
        d = self.lang
        f = n.func.id
        a = [self.expr(x) for x in n.args]
        if f in {"float", "int"}:
            if d == "rs":
                return f"({a[0]} as {TYPE[d][f]})"
            if d == "go":
                return f"{TYPE[d][f]}({a[0]})"
            if d == "c":
                return f"(({TYPE[d][f]}) {a[0]})"
            return f"Math.trunc({a[0]})" if f == "int" else a[0]
        if f in MATH:
            if d == "rs":
                method = {"isfinite": "is_finite", "log": "ln"}.get(f, f)
                return f"({a[0]} as f64).{method}()"
            if d == "go":
                return {"isfinite": "finite"}.get(f, "math." + f.capitalize()) + f"({a[0]})"
            if d == "js":
                return ("Number.isFinite" if f == "isfinite" else f"Math.{f}") + f"({a[0]})"
            return f"{f}({a[0]})"
        if d == "rs":
            args = self.functions[f].args.args
            pre = []
            for i, arg in enumerate(args):
                val = n.args[i]
                if annotation(arg.annotation) in {"V", "P"}:
                    if val.id not in self.args:
                        a[i] = ("&" if arg.arg in self.ro[f] else "&mut ") + a[i]
                elif any(isinstance(node, ast.Subscript) for node in ast.walk(val)):
                    self.temporary += 1
                    tmp = f"arg_{self.temporary}"
                    pre.append(f"let {tmp} = {a[i]}; ")
                    a[i] = tmp
            call = f"{f}({', '.join(a)})"
            return "{ " + "".join(pre) + call + " }" if pre else call
        return f"{f}({', '.join(a)})"

    def declare(self, s, depth):
        d = self.lang
        p = "    " * depth
        kind = annotation(s.annotation)
        var = self.name(s.target.id)
        self.locals[s.target.id] = kind
        if kind in {"V", "P"}:
            assert isinstance(s.value, ast.Call) and s.value.func.id in {"zeros", "izeros"}
            n = self.expr(s.value.args[0])
            if d == "c":
                return p + f"{TYPE[d][kind]} {var}[{n}]; memset({var}, 0, sizeof({var}));"
            if d == "go":
                return p + f"{var} := make([]{TYPE[d][kind]}, {n})"
            if d == "rs":
                return p + f"let mut {var} = vec![{'0.0' if kind == 'V' else '0'}; ({n}) as usize];"
            return p + f"let {var} = new {'Float64Array' if kind == 'V' else 'Int32Array'}({n});"
        v = self.expr(s.value)
        if d == "c":
            return p + f"{TYPE[d][kind]} {var} = {v};"
        if d == "go":
            return p + f"var {var} {TYPE[d][kind]} = {v}"
        if d == "rs":
            return p + f"let mut {var}: {TYPE[d][kind]} = {v};"
        return p + f"let {var} = {v};"

    def loop(self, s, depth):
        d = self.lang
        p = "    " * depth
        args = s.iter.args
        start, end, step = (["0", self.expr(args[0]), "1"] if len(args) == 1 else
                            [self.expr(args[0]), self.expr(args[1]), "1" if len(args) == 2 else ast.unparse(args[2])])
        var = self.name(s.target.id)
        self.locals[s.target.id] = "int"
        cmp = ">" if step.startswith("-") else "<"
        out = []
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
        return out

    def block(self, statements, depth=1):
        d = self.lang
        out = []
        p = "    " * depth
        for s in statements:
            if isinstance(s, ast.AnnAssign):
                out.append(self.declare(s, depth))
                continue
            if d in {"rs", "go"} and isinstance(s, ast.While) and isinstance(s.test, ast.Constant) and s.test.value is True:
                out.append(p + ("loop {" if d == "rs" else "for {"))
                out.extend(self.block(s.body, depth + 1))
                out.append(p + "}")
                continue
            if isinstance(s, (ast.If, ast.While)):
                test = self.expr(s.test)
                cond = f"({test})" if d in {"c", "js"} and not test.startswith("(") else test
                head = "if " if isinstance(s, ast.If) else ("for " if d == "go" else "while ")
                out.append(p + head + cond + " {")
                out.extend(self.block(s.body, depth + 1))
                if s.orelse:
                    out.append(p + "} else {")
                    out.extend(self.block(s.orelse, depth + 1))
                out.append(p + "}")
                continue
            if isinstance(s, ast.For):
                out.extend(self.loop(s, depth))
                continue
            if isinstance(s, ast.Assign):
                line = f"{self.expr(s.targets[0])} = {self.expr(s.value)}"
            elif isinstance(s, ast.Expr):
                line = self.expr(s.value)
            elif isinstance(s, ast.Return):
                line = "return" + (" " + self.expr(s.value) if s.value is not None else "")
            elif isinstance(s, ast.Continue):
                line = "continue"
            elif isinstance(s, ast.Break):
                line = "break"
            else:
                raise ValueError(ast.dump(s))
            out.append(p + line + ("" if d == "go" else ";"))
        return out

    def function(self, f):
        d = self.lang
        self.args = {a.arg for a in f.args.args}
        self.locals = {a.arg: annotation(a.annotation) for a in f.args.args}
        ret = annotation(f.returns)
        args = []
        for a, kind in self.locals.items():
            ro = a in self.ro[f.name]
            if d == "js":
                args.append(a)
            elif d == "c":
                term = TYPE[d][kind]
                args.append(f"{'const ' if ro else ''}{term} *{a}" if kind in {"V", "P"} else f"{term} {a}")
            elif d == "rs":
                term = TYPE[d][kind]
                if kind in {"V", "P"}:
                    term = f"&{'mut ' if not ro else ''}[{term}]"
                args.append(f"{a}: {term}")
            else:
                args.append(f"{a} {'[]' if kind in {'V', 'P'} else ''}{TYPE[d][kind]}")
        names = ", ".join(args)
        sig = {"c": f"static {TYPE['c'][ret]} {f.name}({names})", "rs": f"fn {f.name}({names}) -> {TYPE['rs'][ret]}",
               "go": f"func {f.name}({names}) {TYPE['go'][ret]}", "js": f"function {f.name}({names})"}[d]
        if d == "c":
            self.prototypes.append(sig.rstrip() + ";")
        body = self.block(f.body)
        if d == "c":
            body = ["    (void)" + a + ";" for a in self.locals if a in self.args] + body
        return "\n".join([sig.rstrip() + " {", *body, "}", ""])


PRE = {
    "c": """#define _POSIX_C_SOURCE 200809L
#include <math.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
""",
    "rs": """#![allow(unused_mut, unused_parens, unused_variables, unused_assignments, dead_code, while_true)]
use std::time::Instant;
""",
    "go": """package main

import ("fmt"; "math"; "os"; "time")

func finite(x float64) bool { return !math.IsNaN(x) && !math.IsInf(x, 0) }
""",
    "js": """'use strict';
""",
}

POST = {
    "c": """static uint64_t clock_ns(void) {
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (uint64_t)ts.tv_sec * 1000000000u + (uint64_t)ts.tv_nsec;
}
int main(int argc, char **argv) {
    const char *names[] = {"hs", "ctrl", "pack"};
    int work = 0;
    if (argc != 2) { fputs("usage: hs|ctrl|pack\\n", stderr); return 2; }
    while (work < 3 && strcmp(names[work], argv[1]) != 0) ++work;
    if (work == 3) { fputs("unknown workload\\n", stderr); return 2; }
    int first = 0, last = 8, reps = 200, cnt = 0;
    if (work == 1) { first = 9; last = 9; reps = 10; }
    if (work == 2) { first = 10; last = 10; reps = 10; }
    double out[256];
    int info[2] = {0, 0};
    uint64_t start = clock_ns();
    for (int r = 0; r < reps; ++r) {
        cnt = solve_all(first, last, out, info);
        if (cnt < 0) { fputs("solver failure\\n", stderr); return 1; }
    }
    uint64_t ns = clock_ns() - start;
    uint32_t h = 2166136261u;
    for (int i = 0; i < cnt; ++i) {
        double t = out[i] * 1.0e6;
        uint32_t q = (uint32_t)(int32_t)(t < 0 ? t - 0.5 : t + 0.5);
        for (int b = 0; b < 4; ++b) { h = (h ^ (q & 255u)) * 16777619u; q >>= 8; }
    }
    printf("CHECK %u %d %llu\\n", h, info[0], (unsigned long long)ns);
    return 0;
}
""",
    "rs": """fn main() {
    let arg = std::env::args().nth(1).expect("usage: hs|ctrl|pack");
    let work = ["hs", "ctrl", "pack"].iter().position(|x| *x == arg).expect("unknown workload");
    let (first, last, reps) = [(0, 8, 200), (9, 9, 10), (10, 10, 10)][work];
    let mut out = vec![0.0f64; 256];
    let mut info = vec![0isize; 2];
    let mut cnt: isize = 0;
    let start = Instant::now();
    for _ in 0..reps {
        cnt = solve_all(first, last, &mut out, &mut info);
        assert!(cnt >= 0, "solver failure");
    }
    let ns = start.elapsed().as_nanos();
    let mut h: u32 = 2166136261;
    for i in 0..(cnt as usize) {
        let t = out[i] * 1.0e6;
        let mut q = (if t < 0.0 { t - 0.5 } else { t + 0.5 }) as i32 as u32;
        for _ in 0..4 { h = (h ^ (q & 255)).wrapping_mul(16777619); q >>= 8; }
    }
    println!("CHECK {} {} {}", h, info[0], ns);
}
""",
    "go": """func main() {
    if len(os.Args) != 2 { panic("usage: hs|ctrl|pack") }
    work := -1
    for i, name := range []string{"hs", "ctrl", "pack"} {
        if name == os.Args[1] { work = i }
    }
    if work < 0 { panic("unknown workload") }
    first, last, reps := 0, 8, 200
    if work == 1 { first, last, reps = 9, 9, 10 }
    if work == 2 { first, last, reps = 10, 10, 10 }
    out := make([]float64, 256)
    info := make([]int, 2)
    cnt := 0
    start := time.Now()
    for r := 0; r < reps; r++ {
        cnt = solve_all(first, last, out, info)
        if cnt < 0 { panic("solver failure") }
    }
    elapsed := time.Since(start).Nanoseconds()
    h := uint32(2166136261)
    for i := 0; i < cnt; i++ {
        t := out[i] * 1e6
        shift := 0.5
        if t < 0 { shift = -0.5 }
        q := uint32(int32(t + shift))
        for b := 0; b < 4; b++ { h = (h ^ (q & 255)) * 16777619; q >>= 8 }
    }
    fmt.Printf("CHECK %d %d %d\\n", h, info[0], elapsed)
}
""",
    "js": """const work = ['hs', 'ctrl', 'pack'].indexOf(process.argv[2]);
if (work === -1) throw new Error('unknown workload');
const [first, last, reps] = [[0, 8, 200], [9, 9, 10], [10, 10, 10]][work];
const out = new Float64Array(256), info = new Int32Array(2);
for (let r = 0; r < 4; r++) solve_all(first, last, out, info);
let cnt = 0;
const start = process.hrtime.bigint();
for (let r = 0; r < reps; r++) {
    cnt = solve_all(first, last, out, info);
    if (cnt < 0) throw new Error('solver failure');
}
const ns = process.hrtime.bigint() - start;
let hash = 2166136261;
for (let i = 0; i < cnt; i++) {
    const t = out[i] * 1e6;
    let q = Math.trunc(t < 0 ? t - 0.5 : t + 0.5);
    for (let b = 0; b < 4; b++) { hash = Math.imul(hash ^ (q & 255), 16777619); q >>>= 8; }
}
console.log(`CHECK ${hash >>> 0} ${info[0]} ${ns}`);
""",
}


def main():
    path = Path(__file__).with_name("baseline.py")
    funcs = {f.name: f for f in ast.parse(path.read_text()).body if isinstance(f, ast.FunctionDef)}
    selected = {name: fn for name, fn in funcs.items() if name not in SKIP}
    target = sys.argv[1]
    port = Port(target, selected, read_only(selected))
    bodies = "\n".join(port.function(f) for f in selected.values())
    protos = "\n".join(port.prototypes) + "\n\n" if target == "c" else ""
    sys.stdout.write("// Generated from baseline.py by emit_port.py.\n" + PRE[target] + "\n" + protos + bodies + "\n" + POST[target])


if __name__ == "__main__":
    main()
