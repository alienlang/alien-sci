"""Render the annotated scalar benchmark loops to standalone native source."""
import ast

TYPES = {
    'c': dict(int='int32_t', float='double', bool='bool', B='uint8_t', I='int32_t', F='double'),
    'go': dict(int='int', float='float64', bool='bool', B='byte', I='int32', F='float64'),
    'rs': dict(int='i32', float='f64', bool='bool', B='u8', I='i32', F='f64'),
    'js': dict(B='Uint8Array', I='Int32Array', F='Float64Array'),
}
VECTORS = {'B': 'bvec', 'I': 'ivec', 'F': 'fvec'}
OPS = {ast.Add: '+', ast.Sub: '-', ast.Mult: '*', ast.Mod: '%', ast.BitXor: '^', ast.BitOr: '|',
       ast.BitAnd: '&', ast.LShift: '<<', ast.RShift: '>>', ast.Eq: '==', ast.NotEq: '!=',
       ast.Lt: '<', ast.LtE: '<=', ast.Gt: '>', ast.GtE: '>='}


class Renderer:
    def __init__(self, source, lang):
        self.lang = lang
        self.types = TYPES[lang]
        self.functions = [f for f in ast.parse(source).body if isinstance(f, ast.FunctionDef) and f.returns is not None]
        self.signatures = {f.name: [a.annotation.id for a in f.args.args] for f in self.functions}

    def expr(self, node, env):
        e = lambda n: self.expr(n, env)
        if isinstance(node, ast.Name):
            return node.id
        if isinstance(node, ast.Constant):
            if type(node.value) is bool:
                return str(node.value).lower()
            if type(node.value) in (int, float):
                return repr(node.value)
        if isinstance(node, ast.UnaryOp):
            op = {ast.USub: '-', ast.Not: '!'}[type(node.op)]
            return f'({op}{e(node.operand)})'
        if isinstance(node, ast.BoolOp):
            return '(' + (' && ' if isinstance(node.op, ast.And) else ' || ').join(e(n) for n in node.values) + ')'
        if isinstance(node, ast.BinOp):
            return f'({e(node.left)} {OPS[type(node.op)]} {e(node.right)})'
        if isinstance(node, ast.Compare) and len(node.ops) == 1:
            return f'({e(node.left)} {OPS[type(node.ops[0])]} {e(node.comparators[0])})'
        if isinstance(node, ast.Subscript):
            at = self.index(node, env)
            typename = env[node.value.id][0]
            if self.lang == 'go' and typename in ('B', 'I'):
                return f'int({at})'
            if self.lang == 'rs' and typename == 'B':
                return f'({at} as i32)'
            return at
        if isinstance(node, ast.Call) and not node.keywords:
            name = node.func.id
            params = self.signatures[name]
            args = [('&' if self.lang == 'rs' and ty in VECTORS and env[a.id][1] else '') + e(a)
                    for a, ty in zip(node.args, params, strict=True)]
            return f"{name}({', '.join(args)})"
        raise ValueError(ast.dump(node))

    def index(self, node, env):
        i = self.expr(node.slice, env)
        return f'{node.value.id}[{i} as usize]' if self.lang == 'rs' else f'{node.value.id}[{i}]'

    def scalar(self, name, ty, x):
        kind = self.types.get(ty, '')
        return {'c': f'{kind} {name} = {x};', 'go': f'var {name} {kind} = {x}',
                'rs': f'let mut {name}: {kind} = {x};', 'js': f'let {name} = {x};'}[self.lang]

    def vector(self, name, ty, call, env):
        assert call.func.id == VECTORS[ty] and len(call.args) == 2
        n, x = (self.expr(a, env) for a in call.args)
        kind = self.types[ty]
        if self.lang == 'c':
            return [f'{kind} {name}[{n}];', f'for (int32_t a_ = 0; a_ < {n}; ++a_) {name}[a_] = {x};']
        if self.lang == 'go':
            return [f'{name} := make([]{kind}, {n})', f'for a_ := range {name} {{ {name}[a_] = {x} }}']
        if self.lang == 'rs':
            return [f'let mut {name}: [{kind}; {n}] = [{x}; {n}];']
        return [f'const {name} = new {kind}({n}).fill({x});']

    def loop(self, node, env):
        assert node.iter.func.id == 'range' and not node.orelse
        args = node.iter.args
        steps = [self.expr(a, env) for a in args]
        lo, hi, step = ('0', steps[0], '1') if len(steps) == 1 else (*steps, '1') if len(steps) == 2 else steps
        name = node.target.id
        cmp = '>' if step.startswith('(-') else '<'
        body = self.block(node.body, dict(env, **{name: ('int', True)}))
        if self.lang == 'rs':
            return ['{', f'    let mut {name}: i32 = {lo};', f'    while {name} {cmp} {hi} {{',
                    *('        ' + s for s in body), f'        {name} += {step};', '    }', '}']
        declare = {'c': f'int32_t {name} =', 'go': f'{name} :=', 'js': f'let {name} ='}[self.lang]
        for_head = f'{declare} {lo}; {name} {cmp} {hi}; {name} += {step}'
        if self.lang != 'go':
            for_head = '(' + for_head + ')'
        return [f'for {for_head} {{', *('    ' + s for s in body), '}']

    def block(self, nodes, env):
        out = []
        end = '' if self.lang == 'go' else ';'
        for node in nodes:
            if isinstance(node, ast.AnnAssign):
                name, ty = node.target.id, node.annotation.id
                if ty in VECTORS:
                    out.extend(self.vector(name, ty, node.value, env))
                else:
                    out.append(self.scalar(name, ty, self.expr(node.value, env)))
                env[name] = (ty, True)
            elif isinstance(node, ast.Assign) and len(node.targets) == 1:
                dest, = node.targets
                value = self.expr(node.value, env)
                if isinstance(dest, ast.Subscript):
                    ty = env[dest.value.id][0]
                    if self.lang == 'go' and ty in ('I', 'B'):
                        value = f'{self.types[ty]}({value})'
                    if self.lang == 'rs' and ty == 'B':
                        value = f'({value}) as u8'
                    lhs = self.index(dest, env)
                else:
                    assert dest.id in env
                    lhs = dest.id
                out.append(f'{lhs} = {value}{end}')
            elif isinstance(node, ast.If):
                cond = self.expr(node.test, env)
                if self.lang in ('c', 'js') and not cond.startswith('('):
                    cond = f'({cond})'
                out.append(f'if {cond} {{')
                out.extend('    ' + s for s in self.block(node.body, env.copy()))
                if node.orelse:
                    out.append('} else {')
                    out.extend('    ' + s for s in self.block(node.orelse, env.copy()))
                out.append('}')
            elif isinstance(node, ast.For):
                out.extend(self.loop(node, env))
            elif isinstance(node, ast.Return):
                out.append(f'return {self.expr(node.value, env)}{end}')
            elif isinstance(node, ast.Break):
                out.append(f'break{end}')
            else:
                raise ValueError(ast.dump(node))
        return out

    def function(self, fn):
        env = {a.arg: (a.annotation.id, False) for a in fn.args.args}
        args = []
        for name, (ty, _) in env.items():
            k = self.types.get(ty, '')
            if ty in VECTORS:
                k = {'c': f'const {k} *', 'go': f'[]{k}', 'rs': f'&[{k}]', 'js': ''}[self.lang]
            rust_name = ('mut ' if ty not in VECTORS else '') + name
            args.append({'c': f'{k} {name}', 'go': f'{name} {k}', 'rs': f'{rust_name}: {k}', 'js': name}[self.lang])
        ret = self.types.get(fn.returns.id, '')
        sig = f"{fn.name}({', '.join(args)})"
        head = {'c': f'static {ret} {sig}', 'go': f'func {sig} {ret}', 'rs': f'fn {sig} -> {ret}', 'js': f'function {sig}'}[self.lang]
        if self.lang == 'rs':
            head = '#[allow(unused_mut, unused_parens)]\n' + head
        return '\n'.join([head + ' {', *('    ' + s for s in self.block(fn.body, env)), '}'])

    def render(self):
        return '\n\n'.join(self.function(fn) for fn in self.functions) + '\n'
