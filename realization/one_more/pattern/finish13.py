"""Join two halves (pickle of build13.py; the second one with another c_2) and write the tableau.  python3 finish13.py half.pkl out.txt [p]
Unknowns: A21, z2, b1 (linear).  Equations: A z = C z on part 2 and b w z = <w> for the words w, |w| <= p-1, that end in A (or are empty)."""
import sys, pickle, itertools, mpmath as mp, numpy as np
from scipy.linalg import qr
mp.mp.dps = 80
import build13 as B
(A, c, th) = pickle.load(open(sys.argv[1], 'rb')); out = sys.argv[2]; p = int(sys.argv[3]) if len(sys.argv) > 3 else 13
o = B.left(th); S1 = B.half(o, mp.mpf('0.31')); S2 = B.half(o, o.log[3][1])   # c_2 of the right half = its node c_6 (see the repair below)
n1, n2 = len(S1.c), len(S2.c); A1, c1 = S1.A, S1.c
A2 = [[S2.A[n2-1-j][n2-1-i] for j in range(n2)] for i in range(n2)]; c2 = [1-x for x in reversed(S2.c)]
d = min(abs(x-y) for x in c1 for y in c2); print('smallest distance of nodes of the two parts', mp.nstr(d, 5)); assert d > 1e-4
F = lambda M: np.array([[float(x) for x in r] for r in M])
def equations(words, A1, A2, c1, c2, one, conv):
    col = {'': one(n1)}; row = {'': one(n2)}
    def gc(w):
        if w not in col: col[w] = (A1 @ gc(w[1:])) if w[0] == 'A' else c1*gc(w[1:])
        return col[w]
    def gr(w):
        if w not in row: row[w] = (gr(w[:-1]) @ A2) if w[-1] == 'A' else gr(w[:-1])*c2
        return row[w]
    for w in words:
        M = sum((np.outer(gr(w[:i]), gc(w[i+1:])) for i, l in enumerate(w) if l == 'A'), np.zeros((n2, n1), dtype=one(1).dtype)*0)
        pol = [mp.mpf(1)]
        for l in reversed(w): pol = [mp.mpf(0)]+([a/(i+1) for i, a in enumerate(pol)] if l == 'A' else pol)
        yield np.concatenate([M.ravel(), gr(w), gc(w)]), conv(mp.fsum(a/(i+1) for i, a in enumerate(pol)))
words = [''.join(w) for L in range(p) for w in itertools.product('AC', repeat=L) if not w or w[-1] == 'A']
O = lambda M: np.array(M, dtype=object)
def extra(A2, c2, zero, one):
    E = []
    for a in range(n2):
        e = np.array([zero]*(n1*n2+n2+n1)); e[a*n1:(a+1)*n1] = one; e[n1*n2:n1*n2+n2] = A2[a]; e[n1*n2+a] -= c2[a]; E.append(e)
    return E
fE = list(equations(words, F(A1), F(A2), F([c1])[0], F([c2])[0], np.ones, float)); X = extra(F(A2), F([c2])[0], 0.0, 1.0)
E = np.array(X+[e for e, _ in fE]); E /= np.linalg.norm(E, axis=1)[:, None]; E /= np.linalg.norm(E, axis=0)
_, R, piv = qr(E.T, mode='economic', pivoting=True); r = np.abs(np.diag(R)); N = E.shape[1]
print('equations', E.shape[0], 'unknowns', N, 'last diagonal entries of R', r[-4:], 'first', r[0]); sel = sorted(piv[:N])
xe = extra(O(A2), O(c2), mp.mpf(0), mp.mpf(1)); oneO = lambda n: O([mp.mpf(1)]*n)
wl = [words[i-n2] for i in sel if i >= n2]; me = list(equations(wl, O(A1), O(A2), O(c1), O(c2), oneO, lambda x: x))
rows = [list(xe[i]) for i in sel if i < n2]+[list(e) for e, _ in me]; rhs = [mp.mpf(0)]*sum(i < n2 for i in sel)+[y for _, y in me]
u = list(mp.lu_solve(mp.matrix(rows), mp.matrix(rhs)))
A21 = [u[a*n1:(a+1)*n1] for a in range(n2)]; z2 = u[n1*n2:n1*n2+n2]; b1 = u[-n1:]; print('z2', [mp.nstr(x, 4) for x in z2])
# Repair: z vanishes at stage s = n2-2 of part 2 (the reflected stage 2).  Stage q of part 2 has the same node and z_q != 0, q < s.
# x_s -> x_s + x_q commutes with C and keeps A strictly lower triangular: A -> T A T^-1, z -> T z, b -> b T^-1 with T = I + E_sq; weights of part 2 are then not all 1.
b2 = [mp.mpf(1)]*n2; s = n2-2; q = n2-1-5
if abs(z2[s]) < mp.mpf(10)**(-40):
    assert abs(c2[s]-c2[q]) < mp.mpf(10)**(-60) and q < s; z2[s] = z2[q]
    A21[s] = [x+y for x, y in zip(A21[s], A21[q])]; A2[s] = [x+y for x, y in zip(A2[s], A2[q])]      # T A
    for i in range(n2): A2[i][q] -= A2[i][s]                                                        # A T^-1
    b2[q] -= b2[s]
    assert all(abs(A2[i][j]) < mp.mpf(10)**(-40) for i in range(n2) for j in range(i, n2))
assert min(map(abs, z2)) > 1e-12
# scale part 2 to z = 1: A -> D^-1 A D, b -> b D
n = n1+n2; AA = [[mp.mpf(0)]*n for _ in range(n)]
for i in range(n1):
    for j in range(i): AA[i][j] = A1[i][j]
for i in range(n2):
    for j in range(n1): AA[n1+i][j] = A21[i][j]/z2[i]
    for j in range(i): AA[n1+i][n1+j] = A2[i][j]*z2[j]/z2[i]
b = list(b1)+[x*y for x, y in zip(b2, z2)]
print('max |a|', mp.nstr(max(abs(x) for r in AA for x in r), 5), 'max |b|', mp.nstr(max(map(abs, b)), 5))
with open(out, 'w') as f:
    f.write(f'# {n} stages; built to satisfy the caterpillar conditions (linear problems) of order {p}; 60 digits; source finish13.py. NOT a method of that order for nonlinear problems unless stated\n')
    for i in range(n):
        for j in range(i): f.write(f'a {i+1} {j+1} {mp.nstr(AA[i][j], 60)}\n')
    for i in range(n): f.write(f'b {i+1} {mp.nstr(b[i], 60)}\n')
