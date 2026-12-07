"""Render the annotated scalar subset used in kernels.py to native baseline source.

No interpreter or FFI sits inside the timed loop. Unsupported AST nodes fail
rather than silently changing the kernel across languages.
"""

import ast

MATH = {"asinh": "Asinh", "atan2": "Atan2", "cbrt": "Cbrt", "cos": "Cos",
        "hypot": "Hypot", "sin": "Sin", "sinh": "Sinh", "sqrt": "Sqrt"}
OPS = {ast.Add: "+", ast.Sub: "-", ast.Mult: "*", ast.Div: "/", ast.Eq: "==", ast.Lt: "<"}
TYPES = {"c": {"float": "double", "int": "int", "bool": "bool"},
         "rs": {"float": "f64", "int": "i32", "bool": "bool"},
         "go": {"float": "float64", "int": "int", "bool": "bool"}, "js": {}}


class Kernel:
    def __init__(self, source, lang):
        self.tree = ast.parse(source)
        self.lang = lang
        self.types = TYPES[lang]
        self.functions = [x for x in self.tree.body if isinstance(x, ast.FunctionDef)]
        self.arity = {x.name: len(x.returns.slice.elts) if isinstance(x.returns, ast.Subscript) else 1
                      for x in self.functions}

    def expr(self, node):
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Constant):
            if isinstance(node.value, bool):
                return str(node.value).lower()
            if isinstance(node.value, float):
                return repr(node.value) + ("_f64" if self.lang == "rs" else "")
            if isinstance(node.value, int):
                return str(node.value)
        if isinstance(node, ast.BinOp):
            return f"({self.expr(node.left)} {OPS[type(node.op)]} {self.expr(node.right)})"
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.USub):
            return f"(-{self.expr(node.operand)})"
        if isinstance(node, ast.Compare) and len(node.ops) == 1:
            return f"{self.expr(node.left)} {OPS[type(node.ops[0])]} {self.expr(node.comparators[0])}"
        if isinstance(node, ast.Call) and not node.keywords and isinstance(node.func, ast.Name):
            args = [self.expr(x) for x in node.args]
            fn = node.func.id
            if fn == "float":
                return {"c": f"((double){args[0]})", "rs": f"({args[0]} as f64)",
                        "go": f"float64({args[0]})", "js": args[0]}[self.lang]
            if fn in MATH:
                if self.lang == "rs":
                    return f"({args[0]}).{fn}({', '.join(args[1:])})"
                fn = {"go": f"math.{MATH[fn]}", "js": f"Math.{fn}"}.get(self.lang, fn)
            elif fn not in self.arity:
                raise ValueError(f"unknown call: {fn}")
            return f"{fn}({', '.join(args)})"
        raise ValueError(ast.dump(node))

    def assign(self, lhs, rhs, known, used):
        value = self.expr(rhs)
        if isinstance(lhs, ast.Tuple):
            names = [x.id for x in lhs.elts]
            known.update(names)
            if self.lang == "c":
                kind = f"Tuple{len(names)}"
                tmp = f"_{names[0]}_tuple"
                return [f"{kind} {tmp} = {value};"] + [f"double {n} = {tmp}.f{i};" for i, n in enumerate(names)]
            if self.lang == "rs":
                return [f"let ({', '.join(names)}) = {value};"]
            if self.lang == "js":
                return [f"let [{', '.join(names)}] = {value};"]
            return [f"{', '.join(n if n in used else '_' for n in names)} := {value}"]
        name = lhs.id
        typ = "int" if isinstance(rhs, ast.Constant) and type(rhs.value) is int else "float"
        decl = name not in known
        known.add(name)
        if self.lang == "go":
            return [f"{name} {':=' if decl else '='} {value}"]
        pre = {"c": self.types.get(typ, ""), "rs": "let mut", "js": "let"}[self.lang] + " " if decl else ""
        return [f"{pre}{name} = {value};"]

    def returned(self, node):
        if isinstance(node, ast.Tuple):
            v = ", ".join(self.expr(x) for x in node.elts)
            if self.lang == "rs":
                return f"({v})"
            if self.lang == "js":
                return f"[{v}]"
            if self.lang == "c":
                return f"(Tuple{len(node.elts)}){{{v}}}"
            return v
        return self.expr(node)

    def block(self, nodes, known, used):
        out = []
        for node in nodes:
            if isinstance(node, ast.Assign) and len(node.targets) == 1:
                out += self.assign(node.targets[0], node.value, known, used)
            elif isinstance(node, ast.Return):
                out.append(f"return {self.returned(node.value)};")
            elif isinstance(node, ast.If) and not node.orelse:
                cond = self.expr(node.test)
                out.append(f"if {cond} {{" if self.lang in {"go", "rs"} else f"if ({cond}) {{")
                out += self.indent(self.block(node.body, set(known), used))
                out.append("}")
            elif isinstance(node, ast.For) and not node.orelse and node.iter.func.id == "range":
                j, n = node.target.id, self.expr(node.iter.args[0])
                out.append({"c": f"for (int {j}=0; {j}<{n}; ++{j}) {{", "rs": f"for {j} in 0..{n} {{",
                            "go": f"for {j}:=0; {j}<{n}; {j}++ {{", "js": f"for (let {j}=0; {j}<{n}; ++{j}) {{"}[self.lang])
                out += self.indent(self.block(node.body, known | {j}, used))
                out.append("}")
            else:
                raise ValueError(ast.dump(node))
        return out

    @staticmethod
    def indent(lines):
        return ["    " + x for x in lines]

    def definition(self, f):
        typ = self.types
        n = self.arity[f.name]
        names = [x.arg for x in f.args.args]
        params = [typ.get(x.annotation.id, "") for x in f.args.args]
        if self.lang == "c":
            ret = "double" if n == 1 else f"Tuple{n}"
            args = ", ".join(f"{t} {a}" for t, a in zip(params, names))
            head = f"static {ret} {f.name}({args})"
        elif self.lang == "rs":
            ret = "f64" if n == 1 else "(" + ", ".join(["f64"]*n) + ")"
            args = ", ".join(f"{a}: {t}" for t, a in zip(params, names))
            head = f"pub fn {f.name}({args}) -> {ret}"
        elif self.lang == "go":
            ret = "float64" if n == 1 else "(" + ", ".join(["float64"]*n) + ")"
            args = ", ".join(f"{a} {t}" for t, a in zip(params, names))
            head = f"func {f.name}({args}) {ret}"
        else:
            head = f"function {f.name}({', '.join(names)})"
        used = {x.id for x in ast.walk(f) if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Load)}
        return "\n".join([head + " {"] + self.indent(self.block(f.body, set(names), used)) + ["}", ""])

    def render(self):
        if self.lang == "c":
            head = "#include <stdbool.h>\n#include <math.h>\n"
            for n in sorted(set(self.arity.values()) - {1}):
                fields = ",".join(f"f{i}" for i in range(n))
                head += f"typedef struct {{ double {fields}; }} Tuple{n};\n"
        else:
            head = {"go": 'package main\nimport "math"\n', "rs": "#![allow(unused_mut, unused_variables)]\n", "js": '"use strict";\n'}[self.lang]
        end = "module.exports = {utm_value,ecef_value};\n" if self.lang == "js" else ""
        return head + "\n".join(self.definition(f) for f in self.functions) + end
