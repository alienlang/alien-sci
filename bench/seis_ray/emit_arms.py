"""Emit native C11, Rust, Go and Node arms from the shared typed benchmark kernel.

Extend the spherical-harmonics benchmark's small fail-closed emitter with
mutable packed buffers and checks, rather than maintain four numeric ports.
"""
import ast
import importlib.util
from pathlib import Path
import sys


path = Path(__file__).resolve().parents[1] / 'sharm_optics' / 'emit_arms.py'
spec = importlib.util.spec_from_file_location('numeric_emitter', path)
base = importlib.util.module_from_spec(spec)
spec.loader.exec_module(base)
base.MATH |= {'exp', 'abs'}
for types in base.TYPES.values():
    types['Buffer'] = types['Array']


class Emitter(base.Emitter):
    def __init__(self, lang, funcs):
        super().__init__(lang, funcs)
        self.returns['alloc'] = 'Buffer'
        self.signatures = {f.name: [a.annotation.id for a in f.args.args] for f in funcs}

    def typ(self, expr):
        if isinstance(expr, ast.Subscript):
            if self.typ(expr.value) in ('Array', 'Buffer') and self.typ(expr.slice) == 'int':
                return 'float'
            raise ValueError(ast.dump(expr))
        if isinstance(expr, ast.UnaryOp) and isinstance(expr.op, ast.Not):
            return 'bool'
        return super().typ(expr)

    def expr(self, node):
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, ast.Not):
            return f'(!{self.expr(node.operand)})'
        if isinstance(node, ast.Call) and not node.keywords:
            name = node.func.id
            if name == 'abs' and self.lang == 'c':
                return f'fabs({self.expr(node.args[0])})'
            if name in self.signatures and self.lang == 'rs':
                args = []
                for arg, kind in zip(node.args, self.signatures[name], strict=True):
                    val = self.expr(arg)
                    if kind in ('Array', 'Buffer'):
                        val = f'&{"mut " if kind == "Buffer" else ""}{val}[..]'
                    args.append(val)
                return name + '(' + ', '.join(args) + ')'
        return super().expr(node)

    def statement(self, node, indent):
        if isinstance(node, ast.Return) and node.value is None:
            yield indent + ('return' if self.lang == 'go' else 'return;')
        else:
            yield from super().statement(node, indent)

    def function(self, func):
        lines = iter(super().function(func))
        header = next(lines)
        if self.lang == 'rs':
            for arg in func.args.args:
                if arg.annotation.id == 'Buffer':
                    header = header.replace(f'{arg.arg}: Vec<f64>', f'{arg.arg}: &mut [f64]')
        yield header
        yield from lines

    def render(self):
        text = super().render()
        check = {
            'c': 'static void require(bool b) { if (!b) abort(); }\n',
            'rs': 'fn require(b: bool) { assert!(b, "invalid benchmark result"); }\n',
            'go': 'func require(b bool) { if !b { panic("invalid benchmark result") } }\n',
            'js': 'function require(b) { if (!b) throw Error("invalid benchmark result"); }\n',
        }[self.lang]
        prelude = {'c': base.C, 'rs': base.RUST, 'go': base.GO, 'js': base.JS}[self.lang]
        return prelude + check + text[len(prelude):]


if __name__ == '__main__':
    tail = Path(__file__).with_name('kernel.py').read_text().split('# Typed numeric kernel.\n', 1)[1]
    funcs = [f for f in ast.parse(tail).body if isinstance(f, ast.FunctionDef)]
    for lang in ('c', 'rs', 'go', 'js'):
        (Path(sys.argv[1]) / f'arm.{lang}').write_text(Emitter(lang, funcs).render())
