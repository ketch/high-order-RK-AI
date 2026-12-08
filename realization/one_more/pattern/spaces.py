"""Spaces E_k, F_k, hat-E_k, hat-F_k of a tableau (numerical, multiprecision, with reported gaps of the rank decisions).
Usage: python3 spaces.py [name substring]
Vectors are lists of mpf.  A space is kept as an orthonormal basis; a new vector is accepted if its relative remainder is
> tol, and the smallest accepted and the largest rejected remainders are recorded (the 'gap')."""
import sys, itertools
import mpmath as mp
from methods_io import ALL, mp

class Space:
    def __init__(s, n, tol): s.n, s.tol, s.B, s.acc, s.rej = n, tol, [], mp.inf, mp.mpf(0)
    def add(s, v):
        nv = mp.sqrt(sum(x*x for x in v))
        if nv < s.tol: s.rej = max(s.rej, nv); return False
        v = [x/nv for x in v]
        for _ in range(2):
            for b in s.B:
                d = sum(x*y for x, y in zip(v, b)); v = [x-d*y for x, y in zip(v, b)]
        r = mp.sqrt(sum(x*x for x in v))
        if r < s.tol: s.rej = max(s.rej, r); return False
        s.acc = min(s.acc, r); s.B.append([x/r for x in v]); return True
    def copy(s):
        t = Space(s.n, s.tol); t.B = list(s.B); t.acc, t.rej = s.acc, s.rej; return t
    @property
    def dim(s): return len(s.B)

def mv(A, v): return [sum(a*x for a, x in zip(r, v) if a) for r in A]
def vm(v, A): n = len(v); return [sum(v[i]*A[i][j] for i in range(j+1, n)) for j in range(n)]
def ew(c, v): return [x*y for x, y in zip(c, v)]

def col_F(A, c, p, tol):
    n = len(A); F = [None, Space(n, tol)]
    for k in range(2, p):
        S = F[-1].copy()
        for v in F[-1].B[:]:
            S.add(mv(A, v)); S.add(ew(c, v))
        S.add([x - y/k for x, y in zip(mv(A, [t**(k-1) for t in c]), [t**k for t in c])])
        F.append(S)
    return F
def row_F(A, b, c, p, tol):
    n = len(A); h = [x - y*(1-t) for x, y, t in zip(vm(b, A), b, c)]
    S = Space(n, tol); S.add(h); F = [Space(n, tol), S]
    for k in range(2, p):
        S = F[-1].copy()
        for v in F[-1].B[:]:
            S.add(vm(v, A)); S.add(ew(c, v))
        S.add([x - y*(1-t**k)/k for x, y, t in zip(vm([u*t**(k-1) for u, t in zip(b, c)], A), b, c)])
        F.append(S)
    return F
def echelon(rows, order, tol):
    """reduced echelon form with pivots searched in the given order of coordinates"""
    M = [r[:] for r in rows]; out = []; piv = []
    for j in order:
        if not M: break
        i = max(range(len(M)), key=lambda i: abs(M[i][j]))
        if abs(M[i][j]) < tol: continue
        r = M.pop(i); r = [x/r[j] for x in r]
        M = [[x - m[j]*y for x, y in zip(m, r)] for m in M]
        out = [[x - m[j]*y for x, y in zip(m, r)] for m in out]
        out.append(r); piv.append(j)
    assert all(abs(x) < tol for m in M for x in m)
    return out, piv
def annihilator(S, tol, skip=()):
    """basis of rows orthogonal to S, as orthonormal complement; coordinates in skip are forced to be zero"""
    n = S.n; T = Space(n, tol)
    for i in skip: T.add([mp.mpf(int(i == j)) for j in range(n)])
    for b in S.B: T.add(b)
    k = T.dim
    for i in range(n): T.add([mp.mpf(int(i == j)) for j in range(n)])
    assert T.dim == n
    return T.B[k:]
def pivots(S, order, tol): return sorted(echelon(S.B, order, tol)[1])

def report(name):
    p, f, dig = ALL[name]; A, b = f(); n = len(b); tol = mp.mpf(10)**(-dig*0.45)
    c = [sum(r) for r in A]
    print('=====', name, 'n =', n)
    print('nodes:', ' '.join(mp.nstr(x, 6) for x in c)); print('b zero at:', [i+1 for i in range(n) if abs(b[i]) < tol])
    eq = [(i+1, j+1) for i in range(n) for j in range(i+1, n) if abs(c[i]-c[j]) < tol]; print('equal nodes:', eq)
    h = [x - y*(1-t) for x, y, t in zip(vm(b, A), b, c)]; print('|h| =', mp.nstr(max(map(abs, h)), 3))
    F = col_F(A, c, p, tol); G = row_F(A, b, c, p, tol)
    print('k      ', list(range(1, p))); print('dim F_k ', [F[k].dim for k in range(1, p)]); print('dim hF_k', [G[k].dim for k in range(1, p)])
    print('gaps F: accepted >=', mp.nstr(min(s.acc for s in F[2:]), 3), 'rejected <=', mp.nstr(max(s.rej for s in F[2:]), 3),
          ' hF: accepted >=', mp.nstr(min(s.acc for s in G[2:]), 3), 'rejected <=', mp.nstr(max(s.rej for s in G[2:]), 3))
    for k in range(2, min(p-2, 8)):
        print(f'F_{k}: first-entry pivots', [x+1 for x in pivots(F[k], range(n), tol)], f'  hF_{k}: last-entry pivots (counted from the end)',
              sorted(n-x for x in pivots(G[k], range(n-1, -1, -1), tol)))
    # rows on first stages orthogonal to F_k : ends of rows, with functional values
    for k in range(2, p//2+2):
        W = annihilator(F[k], tol, skip=(0,)); R, piv = echelon(W, range(n-1, -1, -1), tol)
        # minimal ends = the ends of rows in W
        RR = sorted(zip(piv, R), key=lambda t: t[0])
        print(f'-- rows on stages >=2 orthogonal to F_{k}: ends', [q+1 for q, _ in RR])
        for q, r in RR[:3]:
            if q > n//2+1: break
            m = [sum(x*t**j for x, t in zip(r, c)) for j in range(1, k+1)]
            s0 = [i+1 for i in range(n) if abs(r[i]) > tol]
            rat = [mp.nstr(m[j+1]/m[j], 8) if abs(m[j]) > tol else '*' for j in range(k-1)]
            print('   end', q+1, 'support', s0, 'ratios of moments m_{j+1}/m_j:', rat)
    return A, b, c, F, G

if __name__ == '__main__':
    for name in ALL:
        if len(sys.argv) < 2 or sys.argv[1] in name: report(name); sys.stdout.flush()
