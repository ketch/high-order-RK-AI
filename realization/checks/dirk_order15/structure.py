"""Numerical test of the structure (not part of the proof).   python3 structure.py CERT_FILE      (decimals with 110 digits)"""
import sys
from mpmath import mp, mpf
mp.dps = 105; N = 23; A = [[mpf(0)]*N for _ in range(N)]; b = [mpf(0)]*N
for l in open(sys.argv[1]):
    w = l.split()
    if w[0] == 'a': A[int(w[1])-1][int(w[2])-1] = mpf(w[3])
    if w[0] == 'b': b[int(w[1])-1] = mpf(w[2])
c = [sum(r) for r in A]; dot = lambda u, v: sum(x*y for x, y in zip(u, v)); Z = [1, 2, 3, 5]
def ech(V):
    """rows reduced with complete pivoting; returns basis, pivots, smallest accepted and largest rejected entry"""
    V = [[x/max(map(abs, v)) for x in v] for v in V if max(map(abs, v)) > mpf(10)**-60]; B = []; lo = mpf(1)
    while V:
        i, j = max(((i, j) for i in range(len(V)) for j in range(N)), key=lambda p: abs(V[p[0]][p[1]])); p = V[i][j]
        if abs(p) < mpf(10)**-50: return B, lo, abs(p)
        lo = min(lo, abs(p)); r = [x/p for x in V.pop(i)]; B.append((j, r)); V = [[x-v[j]*y for x, y in zip(v, r)] for v in V]
    return B, lo, mpf(0)
def rest(B, v):
    v = list(v)
    for j, r in B: q = v[j]; v = [x-q*y for x, y in zip(v, r)]
    return max(map(abs, v))
def spaces(A, D, z, top=8):
    """F_1..F_top from the defects w z - w^(D) z; new words by A, D on defects and (j+1) A D^j z - D^(j+1) z"""
    out = {0: []}; pw = [z]
    for _ in range(top+1): pw.append([d*x for d, x in zip(D, pw[-1])])
    ap = lambda v: [dot(r, v) for r in A]
    for k in range(1, top+1):
        B = [r for _, r in out[k-1][0]] if k > 1 else []; new = [[(k)*x-y for x, y in zip(ap(pw[k-1]), pw[k])]]
        out[k] = ech(B+[ap(r) for r in B]+[[d*x for d, x in zip(D, r)] for r in B]+new)
    return out
F = spaces(A, c, [mpf(1)]*N); Ar = [[A[N-1-j][N-1-i] for j in range(N)] for i in range(N)]; Fh = spaces(Ar, [1-x for x in c[::-1]], b[::-1]); s = lambda x: mp.nstr(x, 3)
for n, G in (('columns', F), ('rows, reflected', Fh)): print(n, 'dim F_1..F_8', [len(G[k][0]) for k in range(1, 9)], 'smallest accepted', s(min(G[k][1] for k in range(1, 9))), 'largest rejected', s(max(G[k][2] for k in range(1, 9))))
W = [i for i in range(N) if i not in Z]; e = lambda j: [mpf(int(i == j)) for i in range(N)]; mulv = lambda *v: [mp.fprod(x) for x in zip(*v)]; big = lambda v: max(map(abs, v))
print('F_5 on W:', s(max(abs(r[i]) for _, r in F[5][0] for i in W)), ' distance of e_2, e_3, e_4, e_6 from F_6:', [s(rest(F[6][0], e(j))) for j in Z], ' b on Z:', [s(b[i]) for i in Z])
t = next(r for _, r in F[6][0] if max(abs(r[i]) for i in W) > mpf(10)**-30); t = [mpf(0) if i in Z else x/t[4] for i, x in enumerate(t)]
ct = mulv(c, t); w = [list(r) for _, r in F[7][0]]                              # h in F_7 with values 0, 0, 1 at stages 5, 7, 8, 0 on Z
best = None
for v in w:
    v = [mpf(0) if i in Z else x for i, x in enumerate(v)]; be = (v[6]-t[6]*v[4])/(ct[6]-t[6]*ct[4]); al = v[4]-be*ct[4]; v = [x-al*y-be*z for x, y, z in zip(v, t, ct)]
    if best is None or abs(v[7]) > abs(best[7]): best = v
h = [x/best[7] for x in best]
print('t =', [mp.nstr(x, 4) for x in t]); print('h =', [mp.nstr(x, 4) for x in h])
print('distance from F_6: t', s(rest(F[6][0], t)/big(t)), '; from F_7: ct', s(rest(F[7][0], ct)/big(ct)), ' h', s(rest(F[7][0], h)/big(h)))
bt = mulv(b, t)[::-1]; print('distance of the row (b_i t_i) from the rows of degree 6 with polynomial 0:', s(rest(Fh[6][0], bt)/big(bt)), ' sum b h^2:', s(dot(b, mulv(h, h))), 'largest term', s(big(mulv(b, h, h))))
ap = lambda v: [dot(r, v) for r in A]; t2 = mulv(t, t)
print('b applied to t^2, ct^2, c^2t^2, th, cth, At^2, A(ct^2), A(th), cAt^2, A^2t^2:', *[s(dot(b, v)) for v in (t2, mulv(c, t2), mulv(c, c, t2), mulv(t, h), mulv(c, t, h), ap(t2), ap(mulv(c, t2)), ap(mulv(t, h)), mulv(c, ap(t2)), ap(ap(t2)))])
print('bA - b(1-c):', s(max(abs(sum(b[i]*A[i][j] for i in range(N))-b[j]*(1-c[j])) for j in range(N))), ' bCA - b(1-c^2)/2:', s(max(abs(sum(b[i]*c[i]*A[i][j] for i in range(N))-b[j]*(1-c[j]**2)/2) for j in range(N))), ' Ac - c^2/2:', s(max(abs(dot(r, c)-x*x/2) for r, x in zip(A, c))))
print('nodes outside [0,1]:', [(i+1, mp.nstr(x, 5)) for i, x in enumerate(c) if x < -mpf(10)**-50 or x > 1+mpf(10)**-50], ' smallest node differences:', sorted((mp.nstr(abs(c[i]-c[j]), 3), j+1, i+1) for i in range(N) for j in range(i) if abs(c[i]-c[j]) < 0.004))
