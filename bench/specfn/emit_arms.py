"""Emit the same scalar benchmark kernels as C, Rust, Go, JavaScript and Python.

This is a restricted, fail-closed backend for the typed numeric subset used by
this benchmark, not a general Alien transpiler. Production Alien files remain
the source of truth for recurrence decisions, iteration bounds and coefficients.
"""

from pathlib import Path
import re
import sys

F, I, B = 'f64', 'i64', 'bool'
ROOT = Path(__file__).resolve().parents[2]
MODULES = dict(b='specfn_bessel', e='specfn_elliptic', o='specfn_other', n='stats_num')
LOOPS = ('bessel-work', 'elliptic-work', 'other-work')

# The Alien arm exercises Result wrappers; these adapters select the same
# numeric kernels for the deterministically valid benchmark input stream.
ADAPTERS = '''
(def- bench-jyk ((v f64) (x f64)) -> (values f64 f64 f64)
  (let* ((i (f64->int (f64+ v 0.5))) (u (f64- v (f64 i))))
    (bind ((j f64) (_j f64) (y f64) (_y f64) (e i64)) (b/jy-pos v x u i)
      (values j (n/scale2 y e) (b/ik-one v x 1 nil)))))
(def- bench-carlson ((x f64) (y f64) (z f64) (p f64)) -> (values f64 f64 f64)
  (values (e/rf x y z) (e/rd x y z) (e/rj x y z p)))
(def- bench-jacobi-phase ((u f64) (a f64) (b f64) (pow2 f64) (left i64)) -> (values f64 f64 f64)
  (let* ((aa (f64* 0.5 (f64+ a b))) (c (f64* 0.5 (f64- a b))))
    (if (or (fx= left 0) (f64< (n/abs c) (f64* 1e-16 aa)))
      (let ((phi (f64* (f64* pow2 u) aa))) (values (m/sin phi) (m/cos phi) phi))
      (bind ((s f64) (co f64) (phi f64)) (bench-jacobi-phase u aa (f64sqrt (f64* a b)) (f64* 2.0 pow2) (fx- left 1))
        (let* ((k (f64/ c aa)) (h (f64* (f64/ a aa) (f64/ b aa)))
               (ks (f64* k s)) (kc (f64* k co)) (cv (f64sqrt (f64+ h (f64* kc kc))))
               (ph (f64* 0.5 (f64+ phi (g/geo-atan2 ks cv))))
               (cos2 (f64- (f64* co cv) (f64* ks s)))
               (sin2 (f64* s (if (f64< kc 0.0) (f64/ h (f64- cv kc)) (f64+ cv kc)))))
          (if (f64< cos2 0.0)
            (let ((sv (f64* (if (f64< (m/sin ph) 0.0) -1.0 1.0) (f64sqrt (f64* 0.5 (f64- 1.0 cos2))))))
              (values sv (f64/ sin2 (f64* 2.0 sv)) ph))
            (let ((cv1 (f64* (if (f64< (m/cos ph) 0.0) -1.0 1.0) (f64sqrt (f64* 0.5 (f64+ 1.0 cos2))))))
              (values (f64/ sin2 (f64* 2.0 cv1)) cv1 ph))))))))
(def- bench-jacobi-kernel ((u f64) (p f64)) -> (values f64 f64 f64 f64)
  (cond
    ((f64= p 0.0) (values (m/sin u) (m/cos u) 1.0 u))
    ((f64= p 1.0)
     (let* ((e (m/exp (f64* -1.0 (n/abs u)))) (d (f64/ (f64* 2.0 e) (f64+ 1.0 (f64* e e)))) (s (m/tanh u)))
       (values s d d (g/geo-atan2 s d))))
    (t (let* ((d0 (f64sqrt (f64- 1.0 p))) (neg (f64< p 0.0)) (b (if neg (f64/ 1.0 d0) d0))
              (arg (if neg (f64* u d0) u)))
         (bind ((s f64) (c f64) (phi f64)) (bench-jacobi-phase arg 1.0 b 1.0 32)
           (let* ((sb (f64* b s)) (d (f64sqrt (f64+ (f64* c c) (f64* sb sb)))))
             (if neg (values (f64/ sb d) (f64/ c d) (f64/ 1.0 d)
                       (f64+ phi (g/geo-atan2 (f64* (f64- b 1.0) (f64* s c)) (f64+ (f64* c c) (f64* b (f64* s s))))))
               (values s c d phi))))))))
(def- bench-legendre-jacobi ((phi f64) (u f64) (p f64)) -> (values f64 f64 f64 f64 f64)
  (bind ((a f64) (b f64) (c f64) (_ph f64)) (bench-jacobi-kernel u p)
    (values (e/legendre-inc phi p 0.0 0) (e/legendre-inc phi p 0.0 1) a b c)))
(def- bench-other ((x f64) (ex f64) (dx f64) (s f64) (a f64)) -> (values f64 f64 f64 f64 f64)
  (values (o/lambert-kernel x nil) (o/lambert-kernel x t) (o/erfcx-pos ex)
    (if (f64< dx 0.0) (f64* -1.0 (o/dawson-pos (f64* -1.0 dx))) (o/dawson-pos dx))
    (o/zeta-sum s a 0 0.0 0.0)))
'''


def parse(s):
    """Read forms while ignoring comments and accepting quoted strings outside the subset."""
    tokens = re.findall(r'"(?:\\.|[^"\\])*"|;[^\n]*|[()]|[^\s();]+', s)
    st = [[]]
    for tok in tokens:
        if tok.startswith(';'):
            continue
        if tok == '(':
            st.append([])
        elif tok == ')':
            a = st.pop()
            st[-1].append(a)
        else:
            st[-1].append(tok)
    if len(st) != 1:
        raise ValueError('unbalanced source')
    return st[0]


def namestr(s):
    return s.replace('/', '_').replace('-', '_').replace('?', '_p')


def definitions():
    def typed(items, scope):
        for entry in items:
            if isinstance(entry, list) and entry[:1] in (['def'], ['def-']) and isinstance(entry[1], str):
                name, args, ret, body = entry[1], entry[2], entry[4], entry[-1]
                if entry[3:4] != ['->']:
                    continue
                if isinstance(ret, list):
                    if ret[0] != 'values' or any(t not in (F, I, B) for t in ret[1:]):
                        continue
                    ret = tuple(ret[1:])
                elif ret not in (F, I, B):
                    continue
                if all(isinstance(a, list) and a[1] in (F, I, B) for a in args):
                    yield scope + name, (scope, args, ret, body)
    d = {}
    for scope, file in MODULES.items():
        module, = parse((ROOT / 'lib' / (file + '.aln')).read_text())
        d.update(typed(module[2:], scope + '/'))
    d.update(typed(parse((ROOT / 'bench/specfn/alien_arm.aln').read_text()), ''))
    d.update(typed(parse(ADAPTERS), ''))
    return d


OP = {key: (op, ty) for pre, typ in [('f64', F), ('fx', I)]
      for op in ('+', '-', '*', '/', '<', '>', '=', '>=', '<=')
      for key, ty in [(pre + op, typ if op in '+-*/' else B)]}
OP.update(fxmod=('%', I), fxand=('&', I), fxshl=('<<', I),
          **{'ieee/f64-ge': ('>=', B), 'ieee/f64-le': ('<=', B)})
MATH = dict(zip(('m/sin', 'm/cos', 'm/exp', 'm/log', 'm/pow', 'm/tanh', 'm/erf', 'f64sqrt',
                 'ieee/f64-floor', 'g/geo-atan2', 'n/abs', 'n/scale2'),
                ('sin', 'cos', 'exp', 'log', 'pow', 'tanh', 'erf', 'sqrt', 'floor', 'atan2', 'fabs', 'ldexp')))


def normalize(x):
    """Desugar a few reader forms to the same branching AST on all arms."""
    if not isinstance(x, list):
        return x
    op, *a = x
    if op == 'cond':
        test, value = a[0]
        return value if test == 't' else ['if', test, value, ['cond', *a[1:]]]
    if op == 'case':
        name, (keys, value), *cs = a
        return value if keys in ('else', 't') else ['if', ['or', *(['fx=', name, key] for key in keys)], value, ['case', name, *cs]]
    if op == 'horner':
        u, *coeffs = a
        out = coeffs.pop()
        for coeff in reversed(coeffs):
            out = ['f64+', coeff, ['f64*', u, out]]
        return out
    if op in ('rat5', 'rat6', 'rat7', 'rat8'):
        deg = int(op[3:]) + 1
        u, ps, qs = a[0], a[1:1 + deg], a[1 + deg:1 + 2 * deg]
        return ['let*', [['__rx', u]], ['f64/', ['horner', '__rx', *ps], ['horner', '__rx', *qs]]]
    if op in ('with-sc64', 'with-hankel-phase-sc'):
        x0, sv, cv, *body = a
        return ['let*', [['__sx', x0], [sv, ['m/sin', '__sx']], [cv, ['m/cos', '__sx']]], *body]
    if op == 'fast-exp-m':
        return ['m/exp', a[1]]
    if op == 'fast-log-m':
        return ['m/log', a[1]]
    if op == 'fast-pow-neg-m':
        return ['m/pow', a[3], a[2]]
    if op == 'small-int-f64':
        return ['f64', ['f64->int', a[0]]]
    if op in ('let', 'let*'):
        binds, *body = a
        kept = [b for b in binds if not (isinstance(b, list) and len(b) == 2 and isinstance(b[1], list)
                and b[1][:1] in (['exp2-tab'], ['mt/exp64-tab-9'], ['mt/log64-tab-6'], ['mt/sc64-tab'], ['h17-tab'], ['inv-k-tab']))]
        if len(kept) != len(binds):
            return [op, kept, *body] if kept else body[-1]
    if op in ('and', 'or'):
        if len(a) <= 1:
            return a[0] if a else ('t' if op == 'and' else 'nil')
        return ['if', a[0], [op, *a[1:]], 'nil'] if op == 'and' else ['if', a[0], 't', [op, *a[1:]]]
    return x


class Emitter:
    def __init__(self, lang, defs):
        self.lang, self.defs = lang, defs
        self.needed, self.tuples = set(), set()
        self.depth = self.serial = 0
        self.lines = []

    def typ(self, t):
        if isinstance(t, tuple):
            self.tuples.add(t)
            if self.lang == 'rs':
                return '(' + ', '.join(map(self.typ, t)) + ')'
            return 'Tuple' + ''.join({F: 'F', I: 'I', B: 'B'}[x] for x in t)
        return {F: 'double', I: 'int64_t', B: 'bool'}[t] if self.lang == 'c' else (
            {F: 'float64', I: 'int64', B: 'bool'}[t] if self.lang == 'go' else t)

    def line(self, s):
        self.lines.append('    ' * self.depth + s)

    def emit(self, s):
        self.line(s + (';' if self.lang in ('c', 'rs', 'js') else ''))

    def enter(self, s):
        self.line(s + (':' if self.lang == 'py' else ' {'))
        self.depth += 1

    def leave(self):
        self.depth -= 1
        if self.lang != 'py':
            self.line('}')

    def fresh(self, ty, expr=None):
        self.serial += 1
        v = 'v' + str(self.serial)
        if expr is None and self.lang == 'py':
            return v
        pre = {'c': self.typ(ty) + ' ', 'rs': 'let mut ', 'go': 'var ', 'js': 'let ', 'py': ''}[self.lang]
        post = (': ' + self.typ(ty)) if self.lang == 'rs' else (' ' + self.typ(ty) if self.lang == 'go' else '')
        self.emit(pre + v + post + (' = ' + expr if expr is not None else ''))
        if self.lang == 'go':
            self.emit('_ = ' + v)
        return v

    def target(self, f):
        return self.scope + f if '/' not in f else f

    def literal(self, x):
        if x in ('t', 'nil'):
            a = ('true' if x == 't' else 'false')
            return a.title() if self.lang == 'py' else a, B
        a = float(x)
        if not re.search('[.eE]', x):
            return ((f'INT64_C({x})' if self.lang == 'c' and abs(int(x)) > 2147483647 else x), I)
        return repr(a), F

    def slots(self, args, env):
        """Evaluate bind, let and let* with their original ordering and lexical scope."""
        op = args[0]
        e = env.copy()
        if op == 'bind':
            v, ty = self.expression(args[2], env)
            v = self.fresh(ty, v)
            for i, (name, t) in enumerate(args[1]):
                assert t == ty[i], (args, ty)
                # An explicitly ignored lane is not read or assigned, but its producer runs once.
                if name.startswith('_'):
                    continue
                access = (f'{v}.p{i}' if self.lang in ('c', 'go') else
                          f'{v}.{i}' if self.lang == 'rs' else f'{v}[{i}]')
                e[name] = self.fresh(t, access), t
        else:
            for name, exp in args[1]:
                v, t = self.expression(exp, e if op == 'let*' else env)
                if isinstance(name, list):
                    assert name[1] == t, (name, t)
                    name = name[0]
                e[name] = self.fresh(t, v), t
        return e

    def return_type(self, x, env):
        # Infer a branch temporary from the same emitter without writing dead code.
        pos, serial = len(self.lines), self.serial
        _, t = self.expression(x, env)
        del self.lines[pos:]
        self.serial = serial
        return t

    def branch(self, c, yes, no, env, dest):
        cond, t = self.expression(c, env)
        assert t == B, (c, t)
        predicate = cond if cond.startswith('(') or self.lang in ('rs', 'go', 'py') else f'({cond})'
        self.enter(f'if {predicate}')
        self.sink(yes, env, dest)
        self.leave()
        if self.lang == 'go':
            self.lines.pop()
            self.enter('} else')
        else:
            self.enter('else')
        self.sink(no, env, dest)
        self.leave()

    def sink(self, x, env, dest=None):
        while True:
            y = normalize(x)
            if y is x:
                break
            x = y
        if isinstance(x, list):
            if x[0] in ('let', 'let*', 'bind'):
                return self.sink(x[-1], self.slots(x, env), dest)
            if x[0] == 'if':
                return self.branch(*x[1:], env, dest)
            if dest is None and self.target(x[0]) == self.func and self.tail:
                temps = [self.fresh(t, self.expression(y, env)[0]) for y, (_, t) in zip(x[1:], self.params)]
                for v, z in zip(self.params, temps):
                    self.emit(f'{v[0]} = {z}')
                return self.emit('continue')
        a, t = self.expression(x, env)
        self.emit(f'{dest} = {a}' if dest is not None else f'return {a}')

    def expression(self, x, env):
        if isinstance(x, str):
            return env[x] if x in env else self.literal(x)
        y = normalize(x)
        if y is not x:
            return self.expression(y, env)
        op, *args = x
        if op in ('let', 'let*', 'bind'):
            return self.expression(x[-1], self.slots(x, env))
        if op == 'if':
            ty = self.return_type(args[1], env)
            dest = self.fresh(ty)
            self.branch(*args, env, dest)
            return dest, ty
        if op == 'f64/' and args[1] == '0.0':
            nan = dict(c='NAN', rs='f64::NAN', go='math.NaN()', js='NaN', py='math.nan')[self.lang]
            if args[0] == '0.0':
                return nan, F
            a, _ = self.expression(args[0], env)
            inf = dict(c='INFINITY', rs='f64::INFINITY', go='math.Inf(1)', js='Infinity', py='math.inf')[self.lang]
            return self.hmath('copysign', [inf, a]), F
        ac = [self.expression(a, env) for a in args]
        v = [a for a, _ in ac]
        if op in OP:
            sym, ty = OP[op]
            if op == 'fx/' and self.lang in ('js', 'py'):
                return ((f'Math.trunc({v[0]} / {v[1]})' if self.lang == 'js' else f'({v[0]} // {v[1]})'), I)
            expr = '(' + f' {"==" if sym == "=" else sym} '.join(v) + ')'
            return (f'({expr} >>> 0)' if op == 'fxand' and self.lang == 'js' else expr), ty
        if op == 'not':
            return (f'(not {v[0]})' if self.lang == 'py' else f'(!{v[0]})'), B
        if op in ('f64', 'f64->int'):
            z = v[0]
            to = F if op == 'f64' else I
            fs = {'c': f'(({self.typ(to)})({z}))', 'rs': f'(({z}) as {to})', 'go': f'{self.typ(to)}({z})',
                  'js': f'Number({z})' if to == F else f'Math.trunc({z})', 'py': f'{"float" if to == F else "int"}({z})'}
            return fs[self.lang], to
        if op == 'values':
            ty = tuple(t for _, t in ac)
            vs = ', '.join(v)
            if self.lang in ('c', 'go'):
                return ('(' + self.typ(ty) + '){' + vs + '}' if self.lang == 'c' else self.typ(ty) + '{' + vs + '}'), ty
            return (f'[{vs}]' if self.lang == 'js' else f'({vs})'), ty
        if op in MATH:
            return self.hmath(MATH[op], v), F
        if op == 'inv-k' or op.endswith('/inv-k'):
            idx = v[0]
            if self.lang == 'c':
                return f'INV_K[(size_t)({idx})]', F
            if self.lang == 'rs':
                return f'INV_K[({idx}) as usize]', F
            return f'INV_K[{idx}]', F
        fn = self.target(op)
        if fn not in self.defs:
            raise ValueError(f'{self.func}: unsupported call {op}')
        self.needed.add(fn)
        return namestr(fn) + '(' + ', '.join(v) + ')', self.defs[fn][2]

    def hmath(self, op, a):
        v = ', '.join(a)
        if op == 'erf' and self.lang in ('rs', 'js'):
            return f'small_erf({v})'
        if op == 'copysign' and self.lang == 'js':
            return f'(({a[1]}) < 0 ? -({a[0]}) : {a[0]})'
        if op == 'ldexp':
            if self.lang == 'c':
                return f'ldexp({a[0]}, (int)({a[1]}))'
            if self.lang == 'go':
                return f'math.Ldexp({a[0]}, int({a[1]}))'
            if self.lang == 'py':
                return f'math.ldexp({a[0]}, int({a[1]}))'
            return f'ldexp_f64({a[0]}, {a[1]})'
        if op == 'fabs' and self.lang == 'js':
            return f'Math.abs({v})'
        if self.lang == 'rs':
            return 'f64::' + {'pow': 'powf', 'log': 'ln', 'fabs': 'abs'}.get(op, op) + '(' + v + ')'
        if self.lang == 'go':
            op = {'atan2': 'Atan2', 'copysign': 'Copysign', 'fabs': 'Abs'}.get(op, op.title())
        return {'c': '', 'go': 'math.', 'js': 'Math.', 'py': 'math.'}[self.lang] + op + '(' + v + ')'

    def signature(self, f, params, ret):
        name = namestr(f)
        if self.lang == 'rs':
            return f'fn {name}(' + ', '.join('mut ' + n + ': ' + self.typ(t) for n, t in params) + ') -> ' + self.typ(ret)
        if self.lang == 'c':
            return 'static ' + self.typ(ret) + ' ' + name + '(' + (', '.join(self.typ(t) + ' ' + n for n, t in params) or 'void') + ')'
        if self.lang == 'go':
            return f'func {name}(' + ', '.join(n + ' ' + self.typ(t) for n, t in params) + ') ' + self.typ(ret)
        return ('def ' if self.lang == 'py' else 'function ') + name + '(' + ', '.join(n for n, _ in params) + ')'

    def compile(self, f):
        self.func = f
        self.scope, args, ret, body = self.defs[f]
        self.params = [(f'p{i}', t) for i, (_, t) in enumerate(args)]
        env = {v: z for (v, _), z in zip(args, self.params)}
        self.serial = 0
        def tails(x):
            q = normalize(x)
            if q is not x:
                return tails(q)
            if not isinstance(x, list):
                return False
            if x[0] in ('let', 'let*', 'bind'):
                return tails(x[-1])
            if x[0] == 'if':
                return any(tails(y) for y in x[2:])
            return self.target(x[0]) == f
        self.tail = tails(body)
        sig = self.signature(f, self.params, ret)
        self.enter(sig)
        if self.tail:
            self.enter(dict(c='for (;;)', rs='loop', go='for', js='for (;;)', py='while True')[self.lang])
        self.sink(body, env)
        if self.tail:
            self.leave()
        self.leave()
        self.line('')
        return sig

    def program(self):
        self.needed.update(LOOPS)
        done = set()
        sigs = []
        while self.needed - done:
            f = min(self.needed - done)
            sigs.append(self.compile(f))
            done.add(f)
        data = []
        for ts in sorted(self.tuples):
            if self.lang == 'c':
                data.append('typedef struct { ' + ' '.join(f'{self.typ(t)} p{i};' for i, t in enumerate(ts)) + ' } ' + self.typ(ts) + ';')
            elif self.lang == 'go':
                data.append('type ' + self.typ(ts) + ' struct { ' + ' '.join(f'p{i} {self.typ(t)};' for i, t in enumerate(ts)) + ' }')
        if self.lang == 'c':
            data.extend(a + ';' for a in sigs)
        return HEADER[self.lang] + '\n'.join([*data, '', *self.lines]) + DRIVER[self.lang]


INV_K_LIST = ', '.join(['0.0'] + [repr(1.0 / k) for k in range(1, 65)])
HEADER = {
    'c': f'''#include <inttypes.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <math.h>
#include <stdio.h>
#include <time.h>
static const double INV_K[65] = {{{INV_K_LIST}}};
''',
    'go': f'package main\nimport ("fmt"; "math"; "time")\nvar INV_K = [65]float64{{{INV_K_LIST}}}\n',
    'rs': f'''#![allow(unused_mut, unused_variables, dead_code)]
use std::time::Instant;
const INV_K: [f64; 65] = [{INV_K_LIST}];
// The matching workload calls erfcx only for x >= 0.5. This arm is unreachable.
fn small_erf(_: f64) -> f64 {{ panic!("erf outside benchmark domain") }}
fn ldexp_f64(v: f64, d: i64) -> f64 {{
    if (-1022..=1023).contains(&d) {{ v * f64::from_bits(((d + 1023) as u64) << 52) }}
    else {{ v * 2.0_f64.powi(d.clamp(-2200, 2200) as i32) }}
}}
''',
    'js': f'"use strict";\nconst INV_K = [{INV_K_LIST}];\nfunction small_erf() {{ throw Error("erf outside benchmark domain"); }}\nfunction ldexp_f64(v, d) {{ return v * Math.pow(2, d); }}\n',
    'py': f'import math\nimport time\nimport numpy as np\nINV_K = ({INV_K_LIST})\n',
}
DRIVER = {
    'c': '''
static int64_t tick(void) {
    struct timespec ts; timespec_get(&ts, TIME_UTC);
    return INT64_C(1000000000) * ts.tv_sec + ts.tv_nsec;
}
int main(void) {
    int64_t a=bessel_work(0,16384,17), b=elliptic_work(0,16384,17), c=other_work(0,16384,17);
    int64_t t0=tick(), x=bessel_work(0,100000,17), t1=tick();
    int64_t y=elliptic_work(0,100000,17), t2=tick(), z=other_work(0,200000,17), t3=tick();
    int64_t out[]={t1-t0,t2-t1,t3-t2,x,y,z,a,b,c};
    for (int i=0;i<9;i++) printf("%" PRId64 "%c",out[i],i==8?'\\n':' ');
    return 0;
}
''',
    'go': '''
func main() {
    a := bessel_work(0,16384,17); b := elliptic_work(0,16384,17); c := other_work(0,16384,17)
    t0 := time.Now(); x := bessel_work(0,100000,17); t1 := time.Now()
    y := elliptic_work(0,100000,17); t2 := time.Now(); z := other_work(0,200000,17); t3 := time.Now()
    fmt.Println(t1.Sub(t0).Nanoseconds(),t2.Sub(t1).Nanoseconds(),t3.Sub(t2).Nanoseconds(),x,y,z,a,b,c)
}
''',
    'rs': '''
fn main() {
    let a=bessel_work(0,16384,17); let b=elliptic_work(0,16384,17); let c=other_work(0,16384,17);
    let t0=Instant::now(); let x=bessel_work(0,100000,17); let t1=Instant::now();
    let y=elliptic_work(0,100000,17); let t2=Instant::now(); let z=other_work(0,200000,17); let t3=Instant::now();
    println!("{} {} {} {} {} {} {} {} {}",(t1-t0).as_nanos(),(t2-t1).as_nanos(),(t3-t2).as_nanos(),x,y,z,a,b,c);
}
''',
    'js': '''
const a=bessel_work(0,16384,17), b=elliptic_work(0,16384,17), c=other_work(0,16384,17);
const tick=process.hrtime.bigint;
const t0=tick(), x=bessel_work(0,100000,17), t1=tick();
const y=elliptic_work(0,100000,17), t2=tick(), z=other_work(0,200000,17), t3=tick();
console.log([t1-t0,t2-t1,t3-t2,x,y,z,a,b,c].join(' '));
''',
    'py': '''
def main():
    # Keep fixed-width batch descriptors. Scalar, branch-heavy kernels use Python's binary64 math.
    n_bessel, n_elliptic, n_other = np.array([100000,100000,200000], dtype=np.int64).tolist()
    a=bessel_work(0,16384,17); b=elliptic_work(0,16384,17); c=other_work(0,16384,17)
    tick=time.perf_counter_ns
    t0=tick(); x=bessel_work(0,n_bessel,17); t1=tick()
    y=elliptic_work(0,n_elliptic,17); t2=tick(); z=other_work(0,n_other,17); t3=tick()
    print(t1-t0,t2-t1,t3-t2,x,y,z,a,b,c)

if __name__ == '__main__':
    main()
''',
}


def main(dest):
    defs = definitions()
    for lang in DRIVER:
        (dest / ('arm.' + lang)).write_text(Emitter(lang, defs).program())


if __name__ == '__main__':
    main(Path(sys.argv[1]))
