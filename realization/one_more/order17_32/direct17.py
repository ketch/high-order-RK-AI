"""The systems Y1, Y2 of NOTES.md, Section 5, as affine polynomial systems (input for msolve, and for compare17.py).

Unknowns: w3..wD (w = f u0, deg u0 = D, D = 4..7); f; s, g (G = t^2-s t+g); m; z (Y1 only); e1, e2, h (= eta') of (REC).  N = t+... = nu0.
 Y1:  t N - 2 J N = (t-z) w,    Y2:  t N - 2 J N = J w;     both:  f N = G w'' - m w
 REC: k(k-1)(M_k - e1 M_{k-1} + e2 M_{k-2}) = h M_k, k = 3..9, M_k = int_0^1 N (1-t)^k dt.
Polynomials in t are handled as coefficient lists, and the two differential equations are tested after N has been inserted.
usage: python3 direct17.py NAME D P [drop=j]     writes msolve input, with f*zz = 1"""
import sys
from math import factorial as F, gcd, lcm
from sympy import QQ
from sympy.polys.rings import ring

def beta(a, b): return QQ(F(a)*F(b), F(a+b+1))             # int_0^1 t^a (1-t)^b
def d(p): return [k*p[k] for k in range(1, len(p))]
def J(p): return [0*p[0]]+[p[k]*QQ(1, k+1) for k in range(len(p))]
def mul(p, q):
    R = [0*p[0]]*(len(p)+len(q)-1)
    for i, a in enumerate(p):
        for j, b in enumerate(q): R[i+j] = R[i+j]+a*b
    return R
def lin(*terms):
    L = max(len(p) for _, p in terms)
    return [sum((a*p[k] for a, p in terms if k < len(p)), 0*terms[0][1][0]) for k in range(L)]
def clear(p):
    L = lcm(*[int(x.denominator) for x in p.coeffs()]); p = p*L; u = 0
    for x in p.coeffs(): u = gcd(u, int(x))
    return p*QQ(1, u)

def system(name, D, drop=0):
    R, w3, w4, w5, w6, w7, f, s, g, m, z, e1, e2, h = ring("w3,w4,w5,w6,w7,f,s,g,m,z,e1,e2,h", QQ)
    o, one = R(0), R(1); w = [o]*3+[w3, w4, w5, w6, w7][:D-2]
    rhs = mul([-z, one], w) if name == 'Y1' else J(w)        # t N - 2 J N: coefficient of t^(k+1) is N_k (k-1)/(k+1)
    assert rhs[0] == rhs[1] == rhs[2] == 0
    N = [o, one]+[rhs[k+1]*QQ(k+1, k-1) for k in range(2, D+1)]
    assert not any(lin((1, mul([o, one], N)), (-2, J(N)), (-1, rhs)))
    eq = lin((f, N), (-1, mul([g, -s, one], d(d(w)))), (m, w)); assert eq[0] == 0; eq = eq[1:]
    te = eq[-1].exquo(w[D]); cm = te.coeff(m); mv = -(te-cm*m).quo_ground(cm); assert te.compose(m, mv) == 0
    eq = [x.compose(m, mv) for x in eq[:-1]]
    M = [sum((N[j]*beta(j, k) for j in range(len(N))), o) for k in range(10)]
    rec = [k*(k-1)*(M[k]-e1*M[k-1]+e2*M[k-2])-h*M[k] for k in range(3, 10)]
    return R, [clear(x) for x in (eq+rec)[:len(eq)+7-drop] if x != 0], dict(w=w, N=N, m=mv)

def text(p, names, P):
    out = []
    for mon, co in p.terms():
        co = int(co) % P if P else int(co)
        if co: out.append(str(co)+''.join('*%s^%d' % (names[i], a) for i, a in enumerate(mon) if a))
    return '+'.join(out).replace('+-', '-') or '0'

if __name__ == '__main__':
    name, D, P = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); opt = dict(a.split('=') for a in sys.argv[4:])
    R, eqs, x = system(name, D, int(opt.get('drop', 0)))
    names = [str(a) for a in R.symbols]; use = [any(mon[i] for p in eqs for mon in p.keys()) for i in range(len(names))]
    V = ['zz']+[n for n, a in zip(names, use) if a]
    E = [text(p, names, P) for p in eqs]+['zz*f-1']
    assert not any('(' in e for e in E)
    sys.stdout.write(','.join(V)+'\n%d\n' % P+',\n'.join(E)+'\n')
