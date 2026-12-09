"""The systems X1, X2, X3 of ../order18_35/NOTES.md, Section 7, written down from the text of Sections 2.4, 5, 6
(before reading normal.py and systems.py there).

Unknowns: coefficients r4..r8 of r (r = (b/c) q for X1, r = om q for X2, X3); f (= b/c or om); s, g (G = t^2-s t+g); m (= mu(c) or ka);
c (X1 and X3); e1, e2, h (= eta') of (REC).  N = t^2 + ..., nu0 = N'.
 X1:  t nu0 = 2 N + r + (t-c) r',   f nu0 = G r''' - m r',  h0 = N
 X2:  t nu0 = 2 N + r,              f nu0 = G r''' - m r',  h0 = N
 X3:  as X2,                                                h0 = (t-c) nu0
 REC: k(k-1)(M_k - e1 M_{k-1} + e2 M_{k-2}) = h M_k, k = 3..9, M_k = int_0^1 h0 (1-t)^k dt.
usage: system(name, D=None, drop=0) -> (ring, equations, dict).  D: r has exact degree D (r_{D+1} = ... = 0, and m inserted).
"""
import sys
from sympy.polys.rings import ring
from sympy import QQ, ZZ
from math import factorial as F, lcm

def beta(a, b):                      # int_0^1 t^a (1-t)^b
    return QQ(F(a)*F(b), F(a+b+1))

def d(p):                            # derivative of a coefficient list
    return [k*p[k] for k in range(1, len(p))]
def mul(p, q):
    R = [0*p[0]]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            R[i+j] = R[i+j]+a*b
    return R
def lin(*terms):                     # sum of (number, list)
    L = max(len(p) for _, p in terms)
    return [sum((a*p[k] for a, p in terms if k < len(p))) for k in range(L)]

def system(name, D=None, drop=0):
    R, r4, r5, r6, r7, r8, f, s, g, m, c, e1, e2, h = ring("r4,r5,r6,r7,r8,f,s,g,m,c,e1,e2,h", QQ)
    z, one = R(0), R(1)
    top = D or 8
    r = [z]*4+[r4, r5, r6, r7, r8][:top-3]
    lhs = r if name in ('X2', 'X3') else lin((1, r), (1, mul([-c, one], d(r))))
    lhs = lhs+[z]*(top+1-len(lhs))
    # t N' - 2 N = lhs:   (k-2) N_k = lhs_k
    assert lhs[0] == 0 and lhs[1] == 0 and lhs[2] == 0
    N = [z, z, one]+[lhs[k]*QQ(1, k-2) for k in range(3, top+1)]
    assert all(x == 0 for x in lin((1, mul([z, one], d(N))), (-2, N), (-1, lhs)))
    G = [g, -s, one]
    eq = [x for x in lin((f, d(N)), (-1, mul(G, d(d(d(r))))), (m, d(r))) if x != 0]
    if D:                            # coefficient of t^(D-1) divided by r_D is linear in m: insert m
        te = eq[-1]; rD = r[D]
        te = te.exquo(rD)
        mv = -(te-te.coeff(m)*m).quo_ground(te.coeff(m))
        assert te.compose(m, mv) == 0
        eq = [x.compose(m, mv) for x in eq[:-1]]
    h0 = N if name != 'X3' else mul([-c, one], d(N))
    M = [sum((h0[j]*beta(j, k) for j in range(len(h0))), z) for k in range(10)]
    rec = [k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-h*M[k] for k in range(3, 10-drop)]
    eqs = [clear(x) for x in eq+rec]
    return R, eqs, dict(r=r, N=N, h0=h0, M=M)

def clear(p):
    L = lcm(*[int(x.denominator) for x in p.coeffs()])
    p = p*L
    from math import gcd
    g = 0
    for x in p.coeffs(): g = gcd(g, int(x))
    return p*QQ(1, g)

def used(eqs):
    R = eqs[0].ring
    u = [False]*R.ngens
    for p in eqs:
        for mon in p.keys():
            for i, a in enumerate(mon):
                if a: u[i] = True
    return u

def text(p, names, P=0):
    out = []
    for mon, co in p.terms():
        co = int(co) % P if P else int(co)
        if co: out.append(str(co)+''.join('*%s^%d' % (names[i], a) for i, a in enumerate(mon) if a))
    return '+'.join(out).replace('+-', '-') or '0'

def write(eqs, inv, P, fmt, extra=''):
    """inv: polynomial that is made invertible with a new variable zz"""
    R = eqs[0].ring
    u = used(eqs+[inv])
    names = [str(x) for x in R.symbols]
    V = ['zz']+[n for n, a in zip(names, u) if a]
    E = [text(p, names, P) for p in eqs]
    iv = [('%s*zz' % t) for t in text(inv, names, P).replace('-', '+-').split('+') if t]
    E.append(('+'.join(iv)+'-1').replace('+-', '-'))
    assert not any('(' in x for x in E)
    if fmt == 'msolve':
        return ','.join(V)+'\n'+str(P)+'\n'+',\n'.join(E)+'\n'
    return ('ring R=%d,(%s),dp;\noption(redSB);option(prot);\nideal I=%s;\nint T=timer;ideal G=slimgb(I);\n"RESULT";size(G);G[1];dim(G);vdim(G);\nquit;\n'
            % (P, ','.join(V), ',\n'.join(E)))

if __name__ == '__main__':
    name = sys.argv[1]; P = int(sys.argv[2]); fmt = sys.argv[3]
    opt = dict(a.split('=') for a in sys.argv[4:])
    R, eqs, x = system(name, int(opt.get('deg', 0)) or None, int(opt.get('drop', 0)))
    if fmt == 'show':
        for p in eqs: print(p)
    else:
        sys.stdout.write(write(eqs, R.gens[0] if opt.get('inv', 'r4') == 'r4' else R.gens[0]*x['r'][-1], P, fmt))
