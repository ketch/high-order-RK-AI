"""equations.py [NAME D]: the systems X1, X2, X3 written down again and compared with generators() of ../../one_more/order18_35b/prove.py.

Own route: start from v0 = v1 t+...+v_(D-3) t^(D-3), not from r.  u0 = J J v0, nu0 = G v0-m u0, N = J nu0, q = J u0, G = t^2-s t+g, all built by integration.
 X1 (one end b != 0, h = A nu_c):  t nu0 = 2 N+f((t-c)u0+J u0)    X2, X3 (b = 0):  t nu0 = 2 N+f J u0      (equations (X1) and (6.1) of the notes)
 h0 = N (X1, X2) or (t-c) nu0 (X3);  (REC) with M_k = int_0^1 h0 (1-t)^k.
The unknowns are the coefficients of r = f q (so f v0 = r''', f u0 = r'), and N is scaled to t^2+....  The first equation gives N; the second one is
f N' = f nu0 = G r'''-m r'.  m is eliminated with its top coefficient (r_D != 0).
Compared: the linear spans over Q of the two lists of equations (after n2 = w1 = w2 = w3 = 1, b = f c, S = 2-e1, G = 1-e1+e2, H = eta'-12)."""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../../one_more/order18_35b'))
from sympy import symbols, Poly, Rational, integrate, Matrix, together, QQ, expand, solve
from sympy.polys.matrices import DomainMatrix
from prove import generators
t, f, s, g, m, c, S, Gh, H = symbols('t f s g m c S G H'); rr = symbols('r4:9')
I = lambda p: integrate(p, t)                                       # polynomials without constant term: integral from 0
def own(name, D):
    r = {k: rr[k-4] for k in range(4, D+1)}
    v0 = sum(x*k*(k-1)*(k-2)*t**(k-3) for k, x in r.items())           # f v0, since q''' = v0 and r = f q
    u0 = expand(I(expand(I(v0)))); q = expand(I(u0)); G = t**2-s*t+g
    fnu = expand(G*v0-m*u0)                                           # f nu0
    # first equation for N with nu0 = N', N = t^2+...: coefficients one after the other
    rhs = expand((t-c)*u0+q) if name == 'X1' else q
    n = symbols('n3:%d' % (D+1)); N = t**2+sum(x*t**(k+3) for k, x in enumerate(n))
    e = Poly(expand(t*N.diff(t)-2*N-rhs), t); sol = solve([e.coeff_monomial(t**k) for k in range(D+2)], n, dict=True); assert len(sol) == 1
    N = expand(N.subs(sol[0])); assert expand(t*N.diff(t)-2*N-rhs) == 0
    eq = Poly(expand(f*N.diff(t)-fnu), t); top = eq.coeff_monomial(t**(D-1)); assert eq.degree() == D-1
    mv = solve(top, m)[0]; eqs = [expand(x.subs(m, mv)) for x in eq.all_coeffs()]
    h0 = N if name != 'X3' else expand((t-c)*N.diff(t))
    M = [integrate(expand(h0*(1-t)**k), (t, 0, 1)) for k in range(10)]; e1 = 2-S; e2 = Gh-1+e1; et = H+12
    eqs += [expand(k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-et*M[k]) for k in range(3, 10)]
    return [x for x in eqs if x != 0], mv
def theirs(name, D):
    names, grp, gens = generators(name, D); val = dict(n2=1, w1=1, w2=1, w3=1, b=f*c); out = []
    sy = [val.get(x, symbols(x)) for x in names]
    for dg, p in gens:
        e = 0
        for mon, co in p.items():
            z = co
            for a, x in zip(mon, sy): z = z*x**a
            e += z
        e = expand(e)
        if e != 0: out.append(e)
    return out
V = list(rr)+[f, s, g, c, S, Gh, H]
def span(E, mons): return DomainMatrix([[QQ(int(Rational(d.get(k, 0)).p), int(Rational(d.get(k, 0)).q)) for k in mons] for d in E], (len(E), len(mons)), QQ)
todo = [(sys.argv[1], int(sys.argv[2]))] if len(sys.argv) > 2 else [(x, D) for x in ('X1', 'X2', 'X3') for D in (5, 6, 7, 8)]
for name, D in todo:
    A, mv = own(name, D); B = theirs(name, D); a = [dict(Poly(x, *V).terms()) for x in A]; b = [dict(Poly(x, *V).terms()) for x in B]
    mons = sorted(set().union(*a, *b)); ra, rb, rab = span(a, mons).rank(), span(b, mons).rank(), span(a+b, mons).rank()
    print('%s deg q = %d: %d own equations (rank %d), %d generators of prove.py (rank %d), together rank %d: %s;  m = %s' % (name, D, len(A), ra, len(B), rb, rab, 'EQUAL SPANS' if ra == rb == rab else 'DIFFERENT', mv), flush=True)
    if len(sys.argv) > 3:
        for x in A: print('   ', x)
