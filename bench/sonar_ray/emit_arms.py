"""Emit the native C11, Rust, Go, and Node ports of the comparison kernel."""
from importlib.util import module_from_spec, spec_from_file_location
from pathlib import Path
import ast
import sys

source = Path(__file__).resolve()
spec = spec_from_file_location('scalar_emitter', source.parents[1] / 'seis_ray' / 'emit_arms.py')
base = module_from_spec(spec)
spec.loader.exec_module(base)
base.base.MATH.add('log')


class Emitter(base.Emitter):
    def expr(self, expr):
        if self.lang == 'rs' and isinstance(expr, ast.Call) and isinstance(expr.func, ast.Name) and expr.func.id == 'log':
            return f'f64::ln({self.expr(expr.args[0])})'
        return super().expr(expr)


def main(out):
    tail = source.with_name('kernel.py').read_text().split('# Typed numeric kernel.\n', 1)[1]
    funcs = [f for f in ast.parse(tail).body if isinstance(f, ast.FunctionDef)]
    for lang in ('c', 'rs', 'go', 'js'):
        (out / f'arm.{lang}').write_text(Emitter(lang, funcs).render())


if __name__ == '__main__':
    main(Path(sys.argv[1]))
