"""ends17.py FILE...   [N], 110 digits.  Right ends of stored methods with d_5..d_9 = 5, 7, 9, 11, 14: the statements of order17_32/NOTES.md, Sections 2.3, 3, 4, 5, that concern one end.
Basic routines (read, ech = elimination with recorded pivots, null, J, T) from ../order18_35b/ends35.py; the tests are new.
nu is found by elimination as the element of T_7(16) and NOT as B-mu u; the relation (U) is found as the null space of six columns with their polynomials, without assuming its coefficients.
'gap': smallest accepted / largest rejected pivot, as powers of 10."""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'order18_35b')); import ends35 as X
from mpmath import mp, mpf
amax, ech, null, L10 = X.amax, X.ech, X.null, X.L10; DEG = X.DEG
def spaces(A, c, eta, K):
    """pairs (column, polynomial): E[k] spans all of them, F[k] those with polynomial 0"""
    n = len(c); one = np.array([mpf(1)]+[mpf(0)]*(DEG-1), object); E = {0: [np.concatenate([eta, one])]}; F = {0: []}; wA = lambda v: np.concatenate([A.dot(v[:n]), X.J(v[n:])]); wC = lambda v: np.concatenate([c*v[:n], X.T(v[n:])])
    for k in range(1, K+1):
        G = ech(E[k-1]+[wA(v) for v in E[k-1]]+[wC(v) for v in E[k-1]], list(range(n, n+k+1))+list(range(n))); E[k] = [v for _, v in G]; F[k] = [v for i, v in G if i < n]; assert len(E[k]) == k+1+len(F[k])
    return E, F, wA, wC
def jacobi(q):
    """coefficients of S, deg S = q, orthogonal to P_(q-1) for the weight t on [0,1], S(0) = 1 (exact)"""
    import sympy as sp; t = sp.Symbol('t'); a = sp.symbols('a1:%d' % (q+1)); p = 1+sum(a[i]*t**(i+1) for i in range(q)); s = sp.solve([sum(sp.Poly(p, t).coeff_monomial(t**i)/(i+j+2) for i in range(q+1)) for j in range(q)], a, dict=True)[0]; return [sp.Integer(1)]+[s[x] for x in a]
def main(fn, tS):
    n, A, b = X.read(fn); o = np.array([mpf(1)]*n, object); c = A.dot(o); h = amax(b.dot(A)-b*(1-c)); A, c, eta = A.T[::-1, ::-1], (1-c)[::-1], b[::-1]; X.acc[:] = [mpf(1)]; X.rej[:] = [mpf(0)]
    E, F, wA, wC = spaces(A, c, eta, 9); d = [len(F[k]) for k in range(5, 10)]; nm = os.path.basename(fn)
    if d != [5, 7, 9, 11, 14]: print(nm, d, 'other dimensions'); return
    ok, r = {}, {}; rel = lambda x, *ys: amax(x)/max(amax(y) for y in ys); e7, e8, e5, e9 = (ech(E[k], range(n)) for k in (7, 8, 5, 9)); TT = lambda e, s: [v for i, v in e if i+1 > s]
    pv = {k: [i+1 for i, _ in ech(F[k], range(n))] for k in (7, 8, 9)}; ok['Piv'] = max(pv[7]) <= 11 and sorted(pv[8]) == list(range(2, 13)) and sorted(pv[9]) == list(range(2, 15))+[16]
    t7 = [len(TT(e7, s)) for s in range(15, 19)]; t8 = [len(TT(e8, s)) for s in range(15, 21)]; ok['dim T_7(15), T_7(16) = 2, 1'] = t7[:2] == [2, 1]; ok['dim T_8(15..17) = 5, 4, 3'] = t8[:3] == [5, 4, 3]
    v, = TT(e5, 11); nu, = TT(e7, 16); k0 = next(i for i in range(DEG) if abs(nu[n+i])/amax(nu[n:]) > X.TOL); ok['order of nu0 = 1'] = k0 == 1; nu = nu/nu[n+1]; u = wA(wA(v)); z = c[15]; Z = lambda x: (lambda a, b_, c_: rel(a-b_+c_, a, b_, c_))(A.dot(A.dot(x)), c*A.dot(x), A.dot(c*x))
    ok['u_16 != 0'] = abs(u[15])/amax(u[:n]) > X.TOL; D = max(i for i in range(DEG) if abs(u[n+i])/amax(u[n:]) > X.TOL); r['Zu'] = Z(u[:n]); r['Z nu'] = Z(nu[:n])
    rk, W = null([wC(nu), wA(nu), wC(u), u, wA(u), nu]); ok['one relation between C nu, A nu, Cu, u, Au, nu'] = rk == 5 and len(W) == 1; w = -W[0]/W[0][0]; f, om = w[2], w[4]      # C nu = w1 A nu+w2 Cu+w3 u+w4 Au+w5 nu
    r['coefficient of A nu is 2'] = abs(w[1]-2); r['coefficient of nu is 0'] = abs(w[5]); r['coefficient of u is -fz'] = abs(w[3]+f*z)/max(abs(f*z), abs(w[3])); terms = [wC(nu), 2*wA(nu), f*wC(u), f*z*u, om*wA(u)]; r['(U)'] = rel(terms[0]-terms[1]-terms[2]+terms[3]-terms[4], *terms)
    ok['nu, A nu, (C-z)u, Au span T_8(16)'] = null([nu, wA(nu), wC(u)-z*u, wA(u)])[0] == 4 == null([nu, wA(nu), wC(u)-z*u, wA(u)]+TT(e8, 16))[0] == len(TT(e8, 16))
    # row f1 on 2..15 orthogonal to F_9, relation (2.1), (REC)
    R = null([np.array([g[i] for g in F[9]], object) for i in range(1, 15)])[1]; ok['dim R_9(15) = 1'] = len(R) == 1; f1 = R[0]; As, cs = A[1:15, 1:15], c[1:15]; f2 = f1.dot(As).dot(As); q, Y = null([f1*cs*cs, f1*cs, f1, f2]); ok['(2.1) unique'] = q == 3; Y = Y[0]/Y[0][0]; s, g, et = -Y[1], Y[2], -Y[3]; ok['x != y'] = abs(s*s-4*g) > X.TOL
    M = [f1.dot(cs**k*eta[1:15]) for k in range(10)]; r['(REC) for f1(t^k), k = 3..9'] = max(abs(k*(k-1)*(M[k]-s*M[k-1]+g*M[k-2])-et*M[k]) for k in range(3, 10))/amax(M[1:])
    N = nu[n:]; u0 = u[n:]; Gv = lambda p: X.T(X.T(p))-s*X.T(p)+g*p; B0 = Gv(v[n:]); rk, W = null([N, B0, u0]); ok['nu0 in <G v0, u0>, G from (2.1)'] = rk == 2 and abs(W[0][0]) > X.TOL*amax(W[0]); be = -W[0][1]/W[0][0]; f, om = f/be, om/be                  # scaling of the text: nu0 = t+.. = G v0-mu u0
    U8 = TT(e8, 16); Q = [x[n:] for x in U8+[wA(x) for x in U8]+[wC(x) for x in U8]]; ok['Lemma 3'] = null(Q)[0] == 8 == null(Q+[x[n:] for x in TT(e9, 16)])[0]
    ftS = abs(sum(a*M[i+1] for i, a in enumerate(tS)))/max(abs(a*M[i+1]) for i, a in enumerate(tS)); nu17 = abs(nu[16])/amax(nu[:n]); bad = [k for k, t in ok.items() if not t]; w_ = max(r.items(), key=lambda t: t[1]); cp = abs(A[16, 15])/amax(A[16, :16])
    print('%-16s n = %d  gap 1e%d/1e%d  tests that fail: %s  worst residual 1e%d (%s)\n      T_7(15..18) %s  T_8(15..20) %s  deg u0 = %d;  needs 32 stages and does not hold: nu_17 rel. 1e%d, f = %s, om = %s, f1(tS) rel. 1e%d;  a_(17,16) rel. 1e%d' % (nm, n, L10(min(X.acc)), L10(max(X.rej)), bad or 'none', L10(w_[1]), w_[0], t7, t8, D, L10(nu17), mp.nstr(f, 5), mp.nstr(om, 5), L10(ftS), L10(cp)), flush=True)
if __name__ == '__main__':
    tS = [mpf(int(a.p))/int(a.q) for a in jacobi(8)]
    for fn in sys.argv[1:]: main(fn, tS)
