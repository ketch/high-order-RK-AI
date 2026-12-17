"""Compile the project formulas into an independent, plain-text arithmetic circuit."""
from fractions import Fraction
from pathlib import Path
import method as M
import exact_halves as H

# Floating values only choose a pivot order. The checker certifies every
# retained division at the selected real root using outward rounding.
nodes, cache = [], {}


class Expr:
    def __init__(self, key, value, constant=None):
        self.id = len(nodes)
        self.key, self.value, self.constant = key, value, constant
        nodes.append(self)
        cache[key] = self

    def __add__(self, other): return binary('+', self, expr(other))
    __radd__ = __add__
    def __sub__(self, other): return binary('-', self, expr(other))
    def __rsub__(self, other): return binary('-', expr(other), self)
    def __neg__(self): return expr(0)-self
    def __mul__(self, other): return binary('*', self, expr(other))
    __rmul__ = __mul__
    def __truediv__(self, other): return binary('/', self, expr(other))
    def __rtruediv__(self, other): return binary('/', expr(other), self)


def expr(x):
    if isinstance(x, Expr):
        return x
    x = Fraction(x)
    key = ('const', str(x))
    return cache.get(key) or Expr(key, float(x), x)


def binary(op, a, b):
    if op in ('+', '*') and b.id < a.id:
        a, b = b, a
    key = (op, a.id, b.id)
    if key in cache:
        return cache[key]
    x, y = a.constant, b.constant
    if op == '+':
        if x == 0: return b
        if y == 0: return a
        f = lambda u, v: u+v
    elif op == '-':
        if a is b: return expr(0)
        if y == 0: return a
        f = lambda u, v: u-v
    elif op == '*':
        if x == 0 or y == 0: return expr(0)
        if x == 1: return b
        if y == 1: return a
        f = lambda u, v: u*v
    else:
        if y == 0: raise ZeroDivisionError
        if y == 1: return a
        if x == 0: return expr(0)
        f = lambda u, v: u/v
    if x is not None and y is not None:
        return expr(f(x, y))
    return Expr(key, f(a.value, b.value))


def solve(matrix, rhs):
    a = [list(row)+list(b) for row, b in zip(matrix, rhs)]
    n = len(a)
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(a[i][j].value))
        a[j], a[k] = a[k], a[j]
        a[j][j+1:] = [v/a[j][j] for v in a[j][j+1:]]
        for i in range(n):
            if i != j:
                a[i][j+1:] = [v-a[i][j]*w for v,w in zip(a[i][j+1:],a[j][j+1:])]
    return [r[n:] for r in a]


def build():
    H.set_field(expr)
    H.iszero = lambda e: expr(e).constant == 0
    H.solve = solve
    d, z, h = [Expr(('input', name), value) for name, value in
               zip(('d', 'z', 'h'), (.6550300660055535, .8594282821956709, .8776911088102192))]
    mid = M.middle(H, d)
    qz = (z+mid[2])*z+mid[3]
    L, X = M.make_left(H, mid, z)
    eq, r, theta, R, S = M.tail(H, L, X, h)
    A, b, c = H.tableau(L, R, theta, S)
    outputs = [('linear'+str(i+1), v) for i,v in enumerate(H.linear_system(X,H.Q(M.C11)))]
    outputs += [('l', mid[2]), ('k', mid[3]), ('quadratic', qz), ('tail', eq), ('r3', r), ('theta', theta),
                ('rho', X[7]), ('sigma', X[8])]
    outputs += [(f'c{i+1}', x) for i,x in enumerate(c)]
    outputs += [(f'a{i+1}_{j+1}', A[i][j]) for i in range(19) for j in range(i)]
    outputs += [(f'b{i+1}', x) for i,x in enumerate(b)]
    needed = {x.id for _, x in outputs}
    for n in reversed(nodes):
        if n.id in needed and n.key[0] in ('+', '-', '*', '/'):
            needed.update(n.key[1:])
    renumber = {old:new for new,old in enumerate(sorted(needed))}
    lines = ['# rk12-19 circuit v1; register indices start at 0',
             '# Root d solves P(d)=0, z solves output quadratic(d,z)=0,',
             '# h solves output tail(d,z,h)=0; use the three open root intervals.',
             '# A[i,j]=output ai_j below the diagonal and zero elsewhere; weights bi.',
             '# const/input/arithmetic lines allocate registers in sequence; out lines name them.',
             '# d polynomial in descending powers', 'P '+' '.join(map(str,M.P)),
             'root d 0.65503006600555 0.65503006600556',
             'root z 0.85942828219567 0.85942828219568',
             'root h 0.87769110881021917262455133096259372855 0.87769110881021917262455133096259372856']
    for old in sorted(needed):
        op, *args = nodes[old].key
        if op in ('+', '-', '*', '/'):
            args = [renumber[i] for i in args]
        lines.append(' '.join(map(str,(op,*args))))
    lines += [f'out {key} {renumber[x.id]}' for key,x in outputs]
    Path(__file__).with_name('rk12_19_exact.txt').write_text('\n'.join(lines)+'\n')
    print(len(needed), 'registers;', len(outputs), 'outputs')


if __name__ == '__main__':
    build()
