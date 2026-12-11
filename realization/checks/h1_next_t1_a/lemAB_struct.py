"""lemAB_struct.py -- checker A: exact test of the structure statements of h1_next Lemmas A, B and h1_t1 Sections 1-3 on the
h1_t1 counterexamples (where, unlike in h1_next's data, the hypotheses of Lemma B hold).
usage: python3 -B lemAB_struct.py WFILE UFILE NODES"""
import sys, random
from fractions import Fraction as Fr
import mycl as L, blocks as B, rblocks as RB
from wss import dpoly

def deg(p): return max(k for k in range(len(p)) if p[k] != 0)
def ordp(p): return min(k for k in range(len(p)) if p[k] != 0)
def ordspace(V): return min(ordp(v) for v in L.span_basis(V, len(V[0])))
def perp(sp_, polys):      # functionals on W1 vanishing on the given polynomials (in W1)
    rows = [sp_.coords(p) for p in polys]
    return L.nullspace(rows, sp_.m) if rows else [[Fr(int(i == j)) for i in range(sp_.m)] for j in range(sp_.m)]
def same(A, Bv, n): return L.rank(A, n) == L.rank(Bv, n) == L.rank(A + Bv, n)
def contains(A, Bv, n): return L.rank(A + Bv, n) == L.rank(A, n)

wf, uf, nd = sys.argv[1:4]
nodes = [Fr(s) for s in nd.split(',')]
out, sp_, M, U = B.run(wf, uf, nodes, 1, verbose=False)
assert out['ok'] and out['Wn_eq_U'], out
m, x, N = sp_.m, sp_.x, sp_.N
W = sp_.Wv
JW = [L.pad(L.Jp(w), N) for w in W]
tW = [L.pad(L.tp(w), N) for w in W]
spU = L.Space(U); Q = [L.pad(q, N) for q in spU.B]
print(wf, 'x', x, 'b', sp_.b, "x'", len(U), "b''", spU.b)
P = M                                           # M_5
Qp = perp(sp_, Q)
print(' Lemma A(iii): P = M_5 equals Q^perp:', same(P, Qp, m), '| deg U = deg W:', max(deg(u) for u in U) == max(deg(w) for w in W))
Kb = L.nullspace(sp_.Rm, m)
PK = B.intersect(P, Kb, m); print(' dim(P cap K) =', len(PK))
kappa = PK[0]
Lam = perp(sp_, JW)
H = perp(sp_, W + tW)
print(' Lemma B: Lambda in P:', contains(P, Lam, m), '| Q in JW:', contains(JW, Q, N), '| DQ in W:', RB.DQ_in_W(sp_, U))
kinL = contains(Lam, [kappa], m)
print(' subcase', 'II (kappa in Lambda)' if kinL else 'I (kappa not in Lambda)', '| kappa in H (h1_t1 (R1)):', contains(H, [kappa], m))
o = ordspace(W); oU = ordspace(U)
print(' ord W', o, 'ord U', oU, '(Lemma B(I): ord U = o + 1:', oU == o + 1, ')')
WJ = L.span_basis(W + JW, N)
print(' W + JW = W1 (H_J):', len(WJ) == m)
# W cap JW versus (DQ)_{>o}
DQ = L.span_basis([L.pad(p, N) for u in U for p in (u, dpoly(u), L.tp(dpoly(u)))], N)
WcapJW = B.intersect(W, JW, N)
DQgt = [v for v in L.span_basis(DQ, N)]
# elements of DQ with zero t^o coefficient
ker_o = L.nullspace([[v[o] for v in DQ]], len(DQ))
DQgt = [[sum(a[i] * DQ[i][k] for i in range(len(DQ))) for k in range(N)] for a in ker_o]
print(' W cap JW = (DQ)_{>o}:', same(WcapJW, DQgt, N), '(dims %d, %d)' % (len(WcapJW), len(DQgt)))
# tD^2 U in W
tD2 = [L.pad(L.tp(dpoly(dpoly(u))), N) for u in U]
print(' t D^2 U in W:', contains(W, tD2, N))
print(' W cap Q = U:', same(B.intersect(W, Q, N), U, N))
# operators on V = W1/Q via P = V^*: a and gamma on P from the stage data
# a f_i = history, gamma f_i = c_i f_i; recover the history of each f_i: S f_i = R g_i with g_i in M_(i-1)
hist = []
for i, f in enumerate(M):
    if i == 0:
        hist.append([Fr(0)] * m); continue
    Rb = [sp_.R(g) for g in M[:i]]
    co = L.solve_coords(L.span_basis(Rb, x), sp_.S(f), x) if L.rank(Rb, x) == i else None
    # R is injective on M_4, so solve directly in M_(i) for i <= 4
    A_ = [[Rb[j][k] for j in range(i)] for k in range(x)]
    sol = L.nullspace([row + [-sv] for row, sv in zip(A_, sp_.S(f))], i + 1)
    sol = [s for s in sol if s[-1] != 0][0]
    a_ = [s / sol[-1] for s in sol[:-1]]
    hist.append([sum(a_[j] * M[j][k] for j in range(i)) for k in range(m)])
# matrices of a, gamma in the basis M of P (coordinates)
def coordsP(v): return L.solve_coords(M, v, m)
amat = [coordsP(h) for h in hist]                         # column i = coords of a f_i
gmat = [[Fr(0)] * 5 for _ in range(5)]
for i in range(5): gmat[i][i] = nodes[i]
def mm(Aa, Bb): return [[sum(Aa[i][k] * Bb[k][j] for k in range(5)) for j in range(5)] for i in range(5)]
Am = [[amat[j][i] for j in range(5)] for i in range(5)]   # Am[i][j]: coefficient of f_i in a f_j
Gm = [[gmat[i][j] for j in range(5)] for i in range(5)]
Z = [[a + b - c for a, b, c in zip(r1, r2, r3)] for r1, r2, r3 in zip(mm(Am, Am), mm(Gm, Am), mm(Am, Gm))]
print(' on P: a^2 = 0:', all(v == 0 for r in mm(Am, Am) for v in r), '| a gamma = gamma a:', mm(Am, Gm) == mm(Gm, Am),
      '| Z = 0:', all(v == 0 for r in Z for v in r))
# eigenvalues carrying a: rank of a on each gamma-eigenspace (gamma diagonal in this basis)
from collections import defaultdict
eig = defaultdict(list)
for i, c in enumerate(nodes): eig[c].append(i)
carry = {}
for c, idx in eig.items():
    sub = [[Am[i][j] for j in idx] for i in idx]
    carry[str(c)] = (len(idx), L.rank(sub, len(idx)) if sub else 0)
print(' eigenvalues of gamma on P: (dim, rank of a):', carry, '| rank a =', L.rank(Am, 5))
