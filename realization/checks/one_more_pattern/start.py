"""Starting values (numerical) for certify.py, read off a stored tableau: the nodes are its row sums.  s8 and s11 are not in the file.
They are defined by nu8(V7[1]+s8 V7[3]) = 0 and nu11(V10[1]+s11 V10[3]) = 0 (names as in half.py), and nu_i(f) = (w 1)_i for any combination w of
words with polynomial f that vanishes on the stages before i; such w are found by elimination.     python3 start.py tableau p > start<p>.txt"""
import sys, itertools, mpmath as mp
mp.mp.dps = 60
def read(fn):
    a = {}; 
    for l in open(fn):
        w = l.split()
        if w and w[0] == 'a': a[int(w[1])-1, int(w[2])-1] = mp.mpf(w[3])
    n = 1+max(i for i, _ in a); return [[a.get((i, j), mp.mpf(0)) for j in range(n)] for i in range(n)]
def words(A, c, n, L):
    out = [([mp.mpf(1)]*n, [mp.mpf(1)]+[mp.mpf(0)]*L)]; lev = out[:]
    for _ in range(L):
        new = []
        for v, f in lev:
            new.append(([mp.fsum(A[i][k]*v[k] for k in range(i)) for i in range(n)], [mp.mpf(0)]+[f[i]/(i+1) for i in range(L)])); new.append(([x*y for x, y in zip(c, v)], [mp.mpf(0)]+f[:L]))
        lev = new; out += new
    return out
def ratio(A, c, i, L, f, g):
    """- nu_i(f)/nu_i(g), polynomials of degree <= L as lists of coefficients of t^1.."""
    W = words(A, c, i+1, L); rows = [[w[0][k] for w in W] for k in range(i)]+[[w[1][d] for w in W] for d in range(L+1)]; m = len(W)
    pd = lambda q: [mp.mpf(0)]*(i+1)+list(q)+[mp.mpf(0)]*(L-len(q)); M = [r+[x, y] for r, x, y in zip(rows, pd(f), pd(g))]; last = [w[0][i] for w in W]+[mp.mpf(0)]*2
    while True:
        q, j = max(((q, j) for q in range(len(M)) for j in range(m)), key=lambda t: abs(M[t[0]][t[1]]))
        if abs(M[q][j]) < mp.mpf(10)**(-30): break
        r = M.pop(q); r = [x/r[j] for x in r]; M = [[x-s[j]*y for x, y in zip(s, r)] for s in M]; last = [x-last[j]*y for x, y in zip(last, r)]
    print('#   consistency', mp.nstr(max(abs(x) for s in M for x in s), 3)); return -last[-2]/last[-1]
J = lambda f: [mp.mpf(0)]+[x/(k+2) for k, x in enumerate(f)]
T = lambda f, x: [(f[k-1] if k else 0)-(x*f[k] if k < len(f) else 0) for k in range(len(f)+1)]
if __name__ == '__main__':
    import half as H
    from ivl import *
    A = read(sys.argv[1]); p = int(sys.argv[2]); c = [mp.fsum(r) for r in A]; q = lambda y: Q(int(mp.nint(y*mp.mpf(10)**65)), 10**65); m = lambda v: [mp.mpf(val(x).lo)/mp.mpf(2)**P for x in v]
    x = [c[3], c[5], c[6], c[7], mp.mpf(1)/3, c[8], c[9], c[10], mp.mpf(1)/3]+([c[11]] if p == 14 else [])
    sp = lambda: H.spaces([q(y) for y in x], p, H.Piv(), want=True); V7, _ = sp(); x[4] = ratio(A, c, 7, 5, m(V7[1]), m(V7[3])); _, V10 = sp(); x[8] = ratio(A, c, 10, 6, m(V10[1]), m(V10[3]))
    for y in x: print(mp.nstr(y, 55))
