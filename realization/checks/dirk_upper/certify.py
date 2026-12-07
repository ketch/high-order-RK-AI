"""(1) Table entries "SDIRK, linear, rational": the matched construction of the author is repeated with assertions that every rank that matters is the
largest possible one, so that the construction lifts from F_P to Q (argument in CHECK.md).  (2) Systems admissible at k: counts and the checker's own test.
(3) All table entries in NOTES.md against author_tables.log.   python3 certify.py"""
import sys, os, re
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, '..', '..', 'dirk', 'upper'); sys.path.insert(0, HERE); sys.path.insert(1, UP); os.chdir(UP)
import numpy as np
import sdirk_matched as SM
from sdirk_matched import *
from fld import Field
g = inv(7); FF = Field(P)
def own_admissible(A, k):
    n = len(A); c = A.sum(axis=1) % P; M = FF.zeros(1, n + k + 1); M[0, :n + 1] = 1
    for _ in range(k):
        X = M[:, :n]; Q = M[:, n:]; JQ = FF.zeros(*Q.shape); tQ = FF.zeros(*Q.shape); tQ[:, 1:] = Q[:, :-1]
        for d in range(k): JQ[:, d + 1] = Q[:, d] * pow(d + 1, -1, P) % P
        M = FF.rref(np.concatenate([M, np.concatenate([FF.dot(X, A.T), JQ], 1), np.concatenate([X * c % P, tQ], 1)]))[0]
    return FF.rank(M[:, :n]) == len(M)
def cert(p, sd, e1, e2):
    R = build(e2, g, sd + 1000, 'rational', None, True); VV = R.space(e2 + 1); V = pairing(VV, e1 + 2); dV = len(V)
    a2 = (e2 + 1) // 2 if e2 else 1; assert dV == e2 + 2 - a2                                 # independent functionals: same dimension over Q
    s = Sys(500, sd); s.first(g); U = s.space(1)
    if e1 > 0:
        U = levels(s, U, 1, e1, g, 'rational')
        while 2 * len(U) > e1 + 1: U = single(s, U, e1, g)
    k = e1; hit = 0
    if e1 == 0: W = U; al = rank(mul(V, W.T)); assert al == min(len(W), dV)
    else:
        W = np.eye(k + 2, dtype=DT)
        while len(U):
            a, w = len(U), len(W); _, pv = rref(mul(V, W.T).T); Vi = V[pv]; al = len(pv); assert al == min(w, dV - hit), 'rank of V on W'
            if al > 2 * a:
                M = mul(Sx(U, s_x := s.rnd.randrange(1, P), g), Vi.T); assert rank(M) == 2 * a; N = null(M); nu = mul(mul(rvec(s.rnd, len(N))[None, :], N), Vi)[0]; hit += 1
            else:
                s_x = s.rnd.randrange(1, P); assert 2 * a < w; M = Sx(U, s_x, g); assert rank(M) == 2 * a; N = null(M); nu = mul(rvec(s.rnd, len(N))[None, :], N)[0]
            assert mul(U, nu[:k + 1][:, None]).any(); s.stage(s_x, g, k + 1, nu); U = cut(U, nu[:k + 1]); W = cut(W, nu)
        assert rank(mul(V, W.T)) == min(len(W), dV - hit)
    while mul(V, W.T).any():
        r0 = rank(mul(V, W.T)); nu = mul(rvec(s.rnd, len(V))[None, :], V)[0]; s.stage(s.rnd.randrange(1, P), g, e1 + 1, nu); W = cut(W, nu); assert rank(mul(V, W.T)) == r0 - 1
    A, b = join(s.matrix(), R.matrix(), p); return len(A)
txt = open('NOTES.md').read()
def rowof(label, nth=0):
    r = [l for l in txt.split('\n') if l.startswith('| ' + label) or l.startswith('| **' + label)][nth]; return [x.strip(' *') for x in r.strip('|').split('|')][1:]
ps = [5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,24,30,36,40]
rat = dict(zip(ps, map(int, rowof('linear, rational'))))
N4 = lambda k: 1 if k == 0 else (k + 1)**2 // 4 + k
for p in ps:
    best = None
    for e1 in sorted({(p-3)//2, p-3-(p-3)//2, (p-3)//2+1, (p-3)//2-1}):
        e2 = p - 3 - e1
        if e1 < 0 or e2 < 0: continue
        try: n = cert(p, 1, e1, e2)
        except Fail as x: print('  ', p, e1, e2, 'Fail', x); continue
        except AssertionError as x: print('  ', p, e1, e2, 'rank assertion', x); continue
        best = min(best or 10**9, n)
    pl = N4((p-2)//2) + N4(p-2-(p-2)//2); print(f'p={p}: SDIRK linear rational, matched with certified ranks {best}, plain join {pl}, NOTES {rat[p]}', flush=True); assert min(best, pl) == rat[p]
# (2)
from sdirk import attempt as att
out = []
for k in list(range(1, 13)) + [16, 19]: s, _ = att(lambda sd: build(k, g, sd, 'optimal')); A = s.matrix(); assert own_admissible(A, k) and not own_admissible(A, k + 1) and len(A) == (k + 2)**2 // 4 and (np.diag(A) == g).all(); out.append((k, len(A)))
print('SDIRK systems with algebraic nodes, admissible at k (own test):', out)
import dbuild as DB
T = DB.sequences(); out = []
for k in list(range(1, 15)) + [16, 18, 20]: s, _ = DB.attempt(lambda sd: DB.linear_system(k, T[0, k]['seq'], sd)); A = s.matrix(); assert own_admissible(A, k) and not own_admissible(A, k + 1); out.append((k, len(A)))
assert [n for _, n in out] == list(map(int, rowof('DIRK', 0))), (out, rowof('DIRK', 0)); print('DIRK systems admissible at k (own test), as in NOTES:', out)
# (3)
L = [l for l in open(os.path.join(HERE, 'author_tables.log'))]; cnt = {}
for l in L: m = re.match(r'p=(\d+) (S?DIRK) (linear|nonlinear)(?: (optimal|rational))?.*?: (\d+) stages', l); cnt[m[2], m[3], m[4], int(m[1])] = int(m[5])
i0 = txt.index('**DIRK** (first stage'); sd = txt[:i0]; di = txt[i0:]
def R(t, lab): r = [l for l in t.split('\n') if re.match(r'\| \**' + lab + r'\** \|', l)][-1]; return dict(zip(ps, [x.strip(' *') for x in r.strip('|').split('|')][1:]))
n = 0
for key, t, lab in ((('SDIRK','linear','optimal'), sd, 'linear'), (('SDIRK','linear','rational'), sd, 'linear, rational'), (('SDIRK','nonlinear','optimal'), sd, 'nonlinear'), (('SDIRK','nonlinear','rational'), sd, 'nonlinear, rational'), (('DIRK','linear',None), di, 'linear'), (('DIRK','nonlinear',None), di, 'nonlinear')):
    row = R(t, lab); q = [p for p in ps if key + (p,) in cnt]; assert all(cnt[key + (p,)] == int(row[p]) for p in q), (key, [(p, cnt[key + (p,)], row[p]) for p in q]); n += len(q); print(key, 'agrees with NOTES at p =', q)
print(n, 'table entries rebuilt and tested')
