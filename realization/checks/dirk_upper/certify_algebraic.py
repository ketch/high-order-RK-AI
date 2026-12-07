"""Table entries "SDIRK, linear" (algebraic nodes): the author's matched construction with assertions: every rank is the expected one, every root used is
a simple root modulo P (Hensel).  python3 certify_algebraic.py p1 p2 ..."""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.join(HERE, '..', '..', 'dirk', 'upper'); sys.path.insert(1, UP); os.chdir(UP)
from sdirk_matched import *
g = inv(7)
NOTES = dict(zip([5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,24,30,36,40], [5,7,9,11,14,17,20,23,26,30,34,38,43,48,53,58,81,124,176,215]))
def need(c, m):
    if not c: raise Fail('RANK ' + m)
def cert(p, sd, e1, e2):
    R = build(e2, g, sd + 1000, 'optimal', None, True); V = pairing(R.space(e2 + 1), e1 + 2); dV = len(V); need(dV == e2 + 2 - ((e2 + 2) // 2 if e2 else 1), 'dV')
    s = Sys(500, sd); s.first(g); U = s.space(1); k = e1; hit = 0
    if e1 == 0: W = U; need(rank(mul(V, W.T)) == min(len(W), dV), 'VW')
    else:
        U = levels(s, U, 1, e1, g, 'optimal')
        while 2 * len(U) > e1 + 2: U = single(s, U, e1, g)
        W = np.eye(k + 2, dtype=DT)
        while len(U):
            a, w = len(U), len(W); _, pv = rref(mul(V, W.T).T); Vi = V[pv]; al = len(pv); need(al == min(w, dV - hit), 'VW'); x = nu = None
            if al > 2 * a: x = s.rnd.randrange(1, P); r = 2 * a
            elif al == 2 * a: pts = list(range(2, a + 4)); x = root_of(s, interpolate(pts, [det(mul(Sx(U, y, g), Vi.T)) for y in pts])); r = 2 * a - 1
            if x is not None:
                M = mul(Sx(U, x, g), Vi.T); need(rank(M) == r, 'matched'); N = null(M); nu = mul(mul(rvec(s.rnd, len(N))[None, :], N), Vi)[0]
                need(mul(U, nu[:k + 1][:, None]).any(), 'useful'); hit += 1
            else:
                if 2 * a < w: x = s.rnd.randrange(1, P); r = 2 * a
                else: _, pc = rref(W); pts = list(range(2, a + 4)); x = root_of(s, interpolate(pts, [det(Sx(U, y, g)[:, pc]) for y in pts])); r = 2 * a - 1
                if x is None: raise Fail('no root')
                M = Sx(U, x, g); need(rank(M) == r, 'free'); N = null(M); nu = mul(rvec(s.rnd, len(N))[None, :], N)[0]; need(mul(U, nu[:k + 1][:, None]).any(), 'useful')
            s.stage(x, g, k + 1, nu); U = cut(U, nu[:k + 1]); W = cut(W, nu)
        need(rank(mul(V, W.T)) == min(len(W), dV - hit), 'VW end')
    while mul(V, W.T).any(): nu = mul(rvec(s.rnd, len(V))[None, :], V)[0]; s.stage(s.rnd.randrange(1, P), g, e1 + 1, nu); W = cut(W, nu)
    A, b = join(s.matrix(), R.matrix(), p); assert linear_order(A, b, p) == p; return len(A)
for p in map(int, sys.argv[1:]):
    best = 10**9; bad = {}
    for sd in range(1, 60):
        for e1 in sorted({(p-3)//2, p-3-(p-3)//2, (p-3)//2+1, (p-3)//2-1}):
            e2 = p - 3 - e1
            if e1 < 0 or e2 < 0: continue
            try: best = min(best, cert(p, sd, e1, e2))
            except Fail as x: bad[str(x)] = bad.get(str(x), 0) + 1
        if best <= NOTES[p]: break
    a, b = (p - 2) // 2, p - 2 - (p - 2) // 2; pl = (a + 2)**2 // 4 + (b + 2)**2 // 4
    print(f'p={p}: matched with certified ranks {best if best < 10**9 else None}, plain join {pl}, NOTES {NOTES[p]}; failures {bad}', flush=True); assert min(best, pl) == NOTES[p]
