"""The four final systems, generated from the supports alone.
Rows (weight, length, last stage) and columns (polynomial, length, first stage) are built from v (3, stage 9) and x (3, stage 6) by the letters A, C and by C-a, C-b where the alternative makes the support shrink.
Every pair with last stage < first stage and total length <= 9 gives an equation <weight*polynomial> = 0.  Saturated by c != 0, c' != 1.  Groebner bases over Q (sympy).
Also: primes at which each system could become solvable.   Run: python3 systems.py"""
from sympy import *
import itertools, sys
t, c, d, a, b, z = symbols('t c d a b z')
def I01(f): return sum(co/Integer(k + 1) for (k,), co in Poly(expand(f), t).terms())
def J(f): return expand(sum(co*t**(k + 1)/Integer(k + 1) for (k,), co in Poly(expand(f), t).terms()))
def Js(f): F = J(f); return expand(F.subs(t, 1) - F)
g, om = expand(diff((t*(t - c))**2, t)), expand(diff(((1 - t)*(t - d))**2, t))
def gen(left, right):
    """left in 'PZ' (stages 6,7), right in 'PZ' (stages 8,9)"""
    rows, cols = [], []
    # columns: first stage.  x:6, C^i x:6, Ax:7 (8 in case Z).  Case P: (C-a)x:8.  (C-b) removes stages 8,9 in case P'.
    X = (J(g), 4, 8) if left == 'Z' else (expand((t - a)*g), 4, 8)
    cols += [(g, 3, 6), (expand(t*g), 4, 6), X] + ([(J(g), 4, 7)] if left == 'P' else [])
    V = (Js(om), 4, 7) if right == 'Z' else (expand((t - b)*om), 4, 7)
    rows += [(om, 3, 9), (expand(t*om), 4, 9), V] + ([(Js(om), 4, 8)] if right == 'P' else [])
    def closure(L, op, sh, pair1, pair2, lo):
        out = list(L); todo = list(L)
        while todo:
            f, k, st = todo.pop()
            if k >= 6: continue
            new = [(op(f), k + 1, st + sh), (expand(t*f), k + 1, st)]
            for pr in (pair1, pair2):
                if pr and st == pr[0]: new.append((expand((t - pr[1])*f), k + 1, st + 2*sh))          # kills both stages of an equal pair, C diagonal
            out += new; todo += new
        return out
    cols = closure(cols, J, 1, (6, a) if left == 'P' else None, (8, b) if right == 'P' else None, 0)
    rows = closure(rows, Js, -1, (9, b) if right == 'P' else None, (7, a) if left == 'P' else None, 0)
    eq = set()
    for (w, k, l), (f, n, st) in itertools.product(rows, cols):
        if k + n <= 9 and l < st:
            h = Poly(expand(I01(w*f)), a, b, c, d).primitive()[1].as_expr(); 
            if h != 0: eq.add(h if Poly(h, a, b, c, d).LC() > 0 else expand(-h))
    return sorted(eq, key=lambda h: (Poly(h, a, b, c, d).total_degree(), str(h)))
if __name__ == '__main__':
    for L, Rr in itertools.product('PZ', 'PZ'):
        eq = gen(L, Rr); V = [x for x in (a, b) if any(h.has(x) for h in eq)] + [c, d]
        print(f'({L}) and ({Rr}\'): {len(eq)} equations, degrees {[Poly(h, *V).total_degree() for h in eq]}', flush=True)
        G = groebner(eq + [1 - z*c*(1 - d)], z, *V, order='grevlex', domain=QQ); print('   Groebner basis over Q:', G.exprs, flush=True); assert G.exprs == [1]
    print('OK')
