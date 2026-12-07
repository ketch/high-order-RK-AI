"""Exact case check for the middle cut 7|8 of a hypothetical point of Cat(10,14) (NOTES.md, Section 6).

Usage:  python3 middle_cut.py monomial          (rank checks over Q, in this process)
        python3 middle_cut.py write DIR         (write one Singular input per parametric case)
Every Singular input computes a standard basis over Q (characteristic 0) and prints UNIT or NONUNIT.
Notation: s = 1-t; om = weight of the row on stages 1..7, g = polynomial of the column on stages 8..14.
"""
import sys, itertools, os
from sympy import symbols, Poly, Rational, expand, Matrix, factorial, integrate, together, fraction, ilcm

t, c, a, d, e, x1, x2, x3, y1, y2, z = symbols('t c a d e x1 x2 x3 y1 y2 z')

def I01(f):
    p = Poly(expand(f), t)
    return expand(sum(co/(m[0]+1) for m, co in p.terms()))

def J(f):
    p = Poly(expand(f), t)
    return expand(sum(co*t**(m[0]+1)/(m[0]+1) for m, co in p.terms()))

refl = lambda f: expand(f.subs(t, 1-t))
MONO = {'G2': [t**3, t**4], 'G3': [t**2, t**3], 'G4': [t**2, t**3, t**4], 'G5': [t, t**2, t**3]}
Phi = expand(t**2*(t-c)**2)
Psi = expand(t*(t-c)*(2*t-c)*(t-a))
PhiR = refl(Phi.subs(c, d))                       # s^2 (s-d)^2
PsiR = refl(Psi.subs({c: d, a: e}, simultaneous=True))

def monomial():
    for (n1, G), (n2, X) in itertools.product(MONO.items(), MONO.items()):
        M = Matrix(len(X), len(G), lambda i, j: I01(refl(X[i])*J(G[j])))
        r = M.rank()
        # om is in the left kernel and g in the right kernel of M; both must be nonzero.
        possible = r < len(X) and r < len(G)
        print(f'G={n1} X={n2}: size {M.shape}, rank {r}, om and g can both be nonzero: {possible}')
        assert not possible

def clear(f):
    f = expand(f)
    if f == 0:
        return None
    den = 1
    for co in Poly(f, *sorted(f.free_symbols, key=str)).coeffs() if f.free_symbols else [f]:
        den = ilcm(den, Rational(co).q)
    return expand(den*f)

def left(br, om):
    """Alternatives at stage 7: I: (t-a) om is a multiple of evaluation at c on t*P_3; II: om kills Phi, t*Phi."""
    if br == 'I':
        return [I01((t-a)*(t-c)*om*t**k) for k in (1, 2, 3)]
    return [I01(om*Phi), I01(om*t*Phi)]

def right(br, g):
    s = 1-t
    if br == 'I':
        return [I01((s-e)*(s-d)*g*s**k) for k in (1, 2, 3)]
    return [I01(g*PhiR), I01(g*t*PhiR)]

# --- Consequences of the conditions, added to the ideals to speed up the computation ---------------------------
# om = (1-t) kappa with kappa in P_3 satisfies linear conditions with matrix MI (case I) or MII (case II).  Hence
# det MI = 0, and kappa is proportional to the vector of maximal minors of the first three rows (which vanish if
# those rows are dependent).  om(c') = 0 for om in X1 (c' = 1-d, d != 0) then gives K(1-d) = 0.
_b = [(1-t)*t**i for i in range(4)]
JPhi6 = expand(60*J(Phi))
def _lin(tests):
    return Matrix(len(tests), 4, lambda i, j: I01(_b[j]*tests[i]))
def _minors(M):
    return [(-1)**j*expand(M[:, [k for k in range(4) if k != j]].det()) for j in range(4)]
_T1 = [expand((t-a)*(t-c)*t**k) for k in (1, 2, 3)]
F_I = expand(_lin(_T1 + [JPhi6]).det())
K_I = sum(k*t**i for i, k in enumerate(_minors(_lin(_T1))))
K_II = sum(k*t**i for i, k in enumerate(_minors(_lin([Phi, expand(t*Phi), JPhi6]))))
_swap = {a: e, c: d, d: c, e: a}

def extra(bl, br):
    L = {'I': [F_I, expand(K_I.subs(t, 1-d))], 'II': [expand(K_II.subs(t, 1-d))]}
    if br == '-':
        return [F_I] if bl == 'I' else []
    return L[bl] + [expand(q.subs(_swap, simultaneous=True)) for q in L[br]]

def charts(n, names):
    """Affine charts covering all nonzero coefficient vectors up to scaling (last nonzero entry 1)."""
    for last in reversed(range(n)):
        yield list(names[:last]) + [1] + [0]*(n-last-1)

def cases():
    G = [Phi, Psi]
    for xn, X in [('X1', [PhiR, PsiR])] + [('X'+k[1:], [refl(m) for m in v]) for k, v in MONO.items()]:
        for ix, xc in enumerate(charts(len(X), (x1, x2))):
            for iy, yc in enumerate(charts(2, (y1,))):
                om = expand(sum(p*q for p, q in zip(xc, X)))
                g = expand(sum(p*q for p, q in zip(yc, G)))
                base = [I01(om*J(h)) for h in G] + [I01(h*J(g)) for h in X] + [I01(om*g), I01(om*t*g)]
                for bl in ('I', 'II'):
                    for br in (('I', 'II') if xn == 'X1' else ('-',)):
                        eqs = base + left(bl, om) + (right(br, g) if br != '-' else []) + extra(bl, br)
                        if (bl, br) == ('I', 'I'):
                            continue                       # treated exactly in case_I_I.py
                        nz = c*d if xn == 'X1' else c
                        yield f'G1_{xn}_{bl}_{br}_x{ix}_y{iy}', [q for q in map(clear, eqs) if q is not None] + [1 - z*nz]

if __name__ == '__main__':
    if sys.argv[1] == 'monomial':
        monomial()
    elif sys.argv[1] == 'write':
        out = sys.argv[2]; os.makedirs(out, exist_ok=True); n = 0
        for name, eqs in cases():
            vs = sorted(set().union(*[q.free_symbols for q in eqs]), key=str, reverse=True)
            with open(f'{out}/{name}.sing', 'w') as f:
                f.write(f'ring r=0,({",".join(map(str, vs))}),dp;\nideal i=')
                f.write(',\n'.join(str(q).replace('**', '^') for q in eqs))
                f.write(f';\nideal g=std(i);\nif(reduce(poly(1),std(g))==0){{"{name} UNIT";}}else{{"{name} NONUNIT dim",dim(std(g));g;}}\nquit;\n')
            n += 1
        print(n, 'cases written')
