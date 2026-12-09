"""ends35.py [-x] [-c] [-r] FILE...   [N], 110 digits, own code (no import).  Both ends of stored explicit methods; statements of order18_35/NOTES.md, Sections 2.2, 3, 4, that concern one end.
Construction: E_k is built from pairs (column, polynomial); F_k = the pairs with polynomial 0 (not the recursion for F_k).  T_k(s), U_k(s) by elimination in the order of the stages, with the polynomials carried along.
Every rank decision records the smallest accepted and the largest rejected pivot (relative to vectors with maximum 1); the worst pair is printed as 'gap'.
-r: right ends only.  -c: control, a wrong value of x+y is used after (2.1).  -x: also exchange uncoupled neighbors among the stages 16..18 and repeat all tests."""
import sys, itertools
from mpmath import mp, mpf
import numpy as np
mp.dps = 110; TOL = mpf(10)**-35; acc, rej = [mpf(1)], [mpf(0)]
L10 = lambda x: int(mp.floor(mp.log10(x))) if x else -999
amax = lambda v: max(abs(t) for t in v) if len(v) else mpf(0)
def read(fn):
    a, b = [], []
    for l in open(fn):
        w = l.split()
        if w and w[0] == 'a': a.append((int(w[1]), int(w[2]), mpf(w[3])))
        elif w and w[0] == 'b': b.append((int(w[1]), mpf(w[2])))
    n = max(i for i, _ in b); A = np.full((n, n), mpf(0), object); B = np.full(n, mpf(0), object)
    for i, j, v in a: A[i-1, j-1] = v
    for i, v in b: B[i-1] = v
    return n, A, B
def ech(V, order):
    """rows V (object arrays); eliminate the coordinates in the given order, partial pivoting among the rows; returns [(coordinate, row)]"""
    V = [v/amax(v) for v in V if amax(v) > TOL]; out = []
    for c in order:
        if not V: break
        j = max(range(len(V)), key=lambda r: abs(V[r][c])); a = abs(V[j][c])
        if a <= TOL: rej.append(a); continue
        acc.append(a); p = V.pop(j); p = p/p[c]; W = []
        for v in V:
            v = v-v[c]*p; v[c] = mpf(0); s = amax(v)
            if s > TOL: W.append(v)                          # not rescaled: errors stay relative to the original size
            else: rej.append(s)
        V = W; out.append((c, p/amax(p)))
    return out
def null(V):
    """relations sum x_i V_i = 0 (full pivoting); returns (rank, list of x)"""
    m = len(V); sc = [amax(v) for v in V]; W = [np.concatenate([v/s, np.array([mpf(int(i == j)) for j in range(m)], object)]) for i, (v, s) in enumerate(zip(V, sc))]; n = len(V[0]); rk = 0
    while W:
        a, i, j = max(((abs(w[j]), i, j) for i, w in enumerate(W) for j in range(n)), key=lambda t: t[0])
        if a <= TOL: rej.append(a); break
        acc.append(a); p = W.pop(i); p = p/p[j]; W = [w-w[j]*p for w in W]; rk += 1
    return rk, [np.array([x/s for x, s in zip(w[n:], sc)], object) for w in W]
def J(f): return np.array([mpf(0)]+[f[i]/(i+1) for i in range(len(f)-1)], object)
def T(f): return np.array([mpf(0)]+list(f[:-1]), object)
DEG = 16; CTRL = '-c' in sys.argv
def analyze(A, c, eta, show, name):
    """returns a dictionary of results, or None if the dimensions are different"""
    n = len(c); mA = lambda v: A.dot(v); mC = lambda v: c*v; one = np.array([mpf(1)]+[mpf(0)]*(DEG-1), object); pair = lambda x, f: np.concatenate([x, f]); col = lambda v: v[:n]; pol = lambda v: v[n:]
    wA = lambda v: pair(mA(col(v)), J(pol(v))); wC = lambda v: pair(mC(col(v)), T(pol(v)))
    acc[:] = [mpf(1)]; rej[:] = [mpf(0)]; E = {0: [pair(eta, one)]}; F = {}
    for k in range(1, 10):
        V = E[k-1]+[wA(v) for v in E[k-1]]+[wC(v) for v in E[k-1]]
        G = ech(V, list(range(n, n+k+1))+list(range(n))); E[k] = [v for _, v in G]; F[k] = [v for i, v in G if i < n]; 
        if not (all(amax(pol(v)) < mpf(10)**-39 for v in F[k]) and len(E[k]) == k+1+len(F[k])): return {'d': 'not decided: badly scaled (largest node %s), ranks unclear at k = %d' % (mp.nstr(amax(c), 3), k)}
    d = [len(F[k]) for k in range(5, 10)]; res = {'d': d}
    if d != [5, 7, 9, 11, 14]: return res
    piv = {k: sorted(i+1 for i, _ in ech(F[k], range(n))) for k in (5, 6, 7, 8, 9)}; res['piv'] = piv
    S = {k: ech(E[k], range(n)) for k in (5, 6, 7, 8, 9)}; TT = lambda k, s: [v for i, v in S[k] if i+1 > s]; res['T7'] = [len(TT(7, s)) for s in range(11, 19)]; res['T8'] = [len(TT(8, s)) for s in range(12, 23)]
    rel = lambda x, *ys: amax(x)/max([amax(y) for y in ys]+[mpf(10)**-300])                       # residual relative to the terms
    r = res['residual'] = {}; ok = res['ok'] = {}
    ok['Piv'] = piv[7][-1] <= 11 and piv[8] == list(range(2, 13)) and piv[9] == list(range(2, 15))+[16]
    v = TT(5, 11); ok['dim T_5(11) = 1'] = len(v) == 1; v = v[0]; v0 = pol(v); lead = next(i for i in range(DEG) if abs(v0[i]) > TOL); res['order v0'] = lead; v = v/v0[lead]
    def Z(x): a = mA(x); p, q, s = mA(a), mC(a), mA(mC(x)); return rel(p-q+s, p, q, s)
    for nm, x in (('Zv', v), ('ZAv', wA(v)), ('ZCv', wC(v))): r[nm] = Z(col(x))
    o = wA(v); u = wA(o); Q2 = [v, wC(v), wC(wC(v)), o, wC(o), u]; ok['dim Q_2(v0) = 6'] = null([pol(x) for x in Q2])[0] == 6
    # rows on the stages 2..m orthogonal to F_k: as null vectors of the transposed matrix
    def R(k, m): return null([np.array([f[i] for f in F[k]], object) if any(abs(f[i]) > 0 for f in F[k]) else np.array([mpf(0)]*len(F[k]), object)+mpf(10)**-200 for i in range(1, m)])[1]
    f1 = R(9, 15); ok['dim R_9(15) = 1'] = len(f1) == 1; f1 = f1[0]; As = A[1:15, 1:15]; cs = c[1:15]; f2 = f1.dot(As).dot(As); q, X = null([f1*cs*cs, f1*cs, f1, f2]); ok['(2.1): exactly one relation'] = len(X) == 1 and q == 3
    X = X[0]/X[0][0]; s, g, et = -X[1], X[2], -X[3]; D = mp.sqrt(s*s-4*g); x, y = (s+D)/2, (s-D)/2; r['(2.1)'] = rel(f1*(cs*cs-s*cs+g)-et*f2, f1*cs*cs, f1*s*cs, f1*g, f2); res['xy'] = (x, y); ok['x != y'] = abs(x-y) > TOL
    M = [f1.dot(cs**k*eta[1:15]) for k in range(10)]; r['(REC) for M_k = f1(t^k), k = 3..9'] = max(rel(np.array([k*(k-1)*(M[k]-s*M[k-1]+g*M[k-2])-et*M[k]], object), np.array(M[1:], object)) for k in range(3, 10))
    if CTRL: s = s+mpf(1)/7                                   # control: wrong sum x+y from here on
    r['x, y are nodes of 12..15'] = max(min(abs(t-c[i]) for i in range(11, 15)) for t in (x, y)); res['node 15'] = c[14]
    kr = [np.array([mp.fsum(row[i-1]*c[i]**j*eta[i] for i in range(1, 11)) for j in range(1, 8)], object) for row in R(7, 11)]; ok['dim R_7(11) = 1'] = len(kr) == 1; r['psi kills Q_2(v0)'] = max(abs(kr[0].dot(pol(w)[1:8]))/(amax(kr[0])*amax(pol(w))) for w in Q2)
    B = wC(wC(v))-s*wC(v)+g*v; CB, Cu, AB, Au = wC(B), wC(u), wA(B), wA(u)
    r['B, u are 0 on 1..15'] = max(rel(B[:15], col(wC(wC(v))), col(wC(v)), col(v)), rel(u[:15], col(u))); ok['Lemma 1: T_7(15) = <B,u>'] = null([B, u])[0] == 2 and null(TT(7, 15)+[B, u])[0] == 2 == len(TT(7, 15))
    q, X = null([CB, AB, Cu, u, Au, B]); ok['Lemma 2: one relation, with CB'] = q == 5 and len(X) == 1 and abs(X[0][0]) > TOL*amax(X[0])
    if not X:
        bad = [k for k, t in ok.items() if not t]; return {'d': '%s; rank of the six columns of Lemma 2: %d; B, u on 1..15: 1e%d; statements that fail: %s' % (d, q, L10(r['B, u are 0 on 1..15']), bad)}
    X = X[0]/X[0][0]; res['relation'] = X; ka, b, rh = -X[2], X[3], X[4]
    r['(R3) coefficient of B is 0, of AB is 2'] = max(abs(X[5]), abs(X[1]+2)); r['(R3)'] = rel(CB-2*AB-ka*Cu+b*u+rh*Au, CB, AB, ka*Cu, b*u, rh*Au); r['ZB'] = Z(col(B)); r['Zu'] = Z(col(u)); ok['dim T_7(16) = 1'] = len(TT(7, 16)) == 1
    t = [3*wA(AB), wC(AB), ka*wC(Au), b*Au, (ka+rh)*wA(Au)]; r['(R4)'] = rel(t[0]-t[1]+t[2]-t[3]-t[4], *t)
    U8 = TT(8, 16); Q = [pol(w) for w in U8+[wA(w) for w in U8]+[wC(w) for w in U8]]; ok['Lemma 3: dim Q_1(U_8(16)) = 8 = dim T_9(16)'] = null(Q)[0] == 8 == len(TT(9, 16)) == null(Q+[pol(w) for w in TT(9, 16)])[0]
    res['G(0) = xy'] = g; res['b'] = b; res['u16'] = u[15]/amax(col(u)); U, Bc = col(u), col(B); z = c[15]; mu = ka-b/z; sg = (2*mu-rh)/z; nu = Bc-mu*U; t = [c*nu, 2*(mA(Bc)-mu*mA(U)), z*sg*mA(U), (b/z)*(c-z)*U]; r['(4.1)'] = rel(t[0]-t[1]-t[2]-t[3], *t); r['nu_16'] = abs(nu[15])/amax(nu)
    # couplings among 16..20, as contributions a_ij u_i relative to the largest one of the stage
    cp = {}
    for j in range(16, 20):
        for i in range(15, j): cp[j+1, i+1] = abs(A[j, i])/max(amax(A[j, :j]), mpf(10)**-300)
    C = {k: w > mpf(10)**-30 for k, w in cp.items()}; res['cp'] = cp; eq = lambda i, j: abs(c[i-1]-c[j-1]) < mpf(10)**-30; unz = all(abs(U[i])/amax(U) > mpf(10)**-30 for i in (15, 16, 17)); nz = all(abs(c[i]) > mpf(10)**-30 for i in (15, 16, 17))
    k = (C[17, 16], C[18, 16], C[18, 17]); ty = '?'
    if k == (0, 0, 0) and unz and nz and not (eq(16, 17) or eq(16, 18) or eq(17, 18)): ty = 'O'
    if k == (1, 0, 0) and eq(16, 17) and not eq(18, 16) and nz: ty = 'A'
    if k in ((0, 1, 0), (0, 0, 1)) and not eq(16, 17) and eq(18, 16 if k[1] else 17) and nz and unz: ty = "O''"
    if k[0] and k[2] and eq(16, 17) and not eq(18, 17): ty = 'Ch'
    res['type'] = ty; mf = lambda t: ka-b/t
    # (SC) at the stages 19, 20 where it applies: contributions only from uncoupled stages with distinct nodes != 0
    sc = []
    for j in (17, 18, 19, 20):
        I = [i for i in range(16, j) if C.get((j, i))] 
        if any(C.get((i, l)) for i in I for l in range(16, i)) or not I: continue
        w = [A[j-1, i-1]*U[i-1]/c[i-1] for i in I]; W = sum(w); zz = [c[i-1] for i in I]; cj = c[j-1]; m1 = sum(a*t for a, t in zip(w, zz)); m2 = sum(a*t*t for a, t in zip(w, zz)); sz = amax(w)
        sc.append('%d:{%s}%s' % (j, ','.join(map(str, I)), ' c = c_%d' % next(i for i in I if eq(i, j)) if any(eq(i, j) for i in I) else ' c new')); r['(SC) at %d' % j] = max(abs(m1-cj*W), abs(m2-cj*cj*W))/sz
    res['SC'] = sc; res['nodes'] = [mp.nstr(c[i], 6) for i in range(15, 21)]; res['gap'] = (L10(min(acc)), L10(max(rej))); return res
def perm(A, c, eta, i):                                        # exchange the stages i, i+1
    p = list(range(len(c))); p[i-1], p[i] = p[i], p[i-1]; return A[np.ix_(p, p)], c[p], eta[p]
def out(name, r):
    if 'piv' not in r: print(name, 'd_5..d_9 =', r['d'], '', flush=True); return
    bad = [k for k, t in r['ok'].items() if not t]; w = max(r['residual'].items(), key=lambda t: t[1])
    print(name, 'd_5..d_9 =', r['d'], ' gap 1e%d / 1e%d' % r['gap'], ' statements that fail:', bad or 'none', ' worst residual 1e%d (%s)' % (L10(w[1]), w[0]), '\n     order of v0', r['order v0'], ' xy = %s  b = %s  u_16 rel. 1e%d' % (mp.nstr(r['G(0) = xy'], 5), mp.nstr(r['b'], 5), L10(abs(r['u16']))),
          ' dim T_8(15..21):', r['T8'][3:10], ' TYPE', r['type'], ' nodes 16..21', *r['nodes'], ' couplings that (SC) covers:', *r['SC'], flush=True)
if __name__ == '__main__':
    x = '-x' in sys.argv
    for fn in [a for a in sys.argv[1:] if a not in ('-x', '-c', '-r')]:
        n, A, b = read(fn); c = A.dot(np.array([mpf(1)]*n, object)); e = np.array([mpf(1)]*n, object); h = amax(b.dot(A)-b*(1-c)); nm = fn.split('/')[-1]
        print('==', nm, 'n =', n, ' defect of bA = b(1-C): 1e%d' % L10(h))
        if '-r' not in sys.argv and not x: out('  left ', analyze(A, c, e, 1, nm))
        if h > mpf(10)**-30: print('  right end: no reflection'); continue
        A2, c2, e2 = A.T[::-1, ::-1], (1-c)[::-1], b[::-1]; r = analyze(A2, c2, e2, 1, nm); out('  right', r)
        if x and 'piv' in r:
            seen = {(16, 17, 18)}; todo = [((16, 17, 18), A2, c2, e2)]
            while todo:
                lab, a, cc, ee = todo.pop()
                for i in (16, 17):
                    if abs(a[i, i-1]) > mpf(10)**-30*amax(a[i, :i]): continue
                    l2 = list(lab); l2[i-16], l2[i-15] = l2[i-15], l2[i-16]; l2 = tuple(l2)
                    if l2 in seen: continue
                    seen.add(l2); q = perm(a, cc, ee, i); rr = analyze(*q, 1, nm); out('    order of stages %s:' % (l2,), rr); todo.append((l2,)+q)
