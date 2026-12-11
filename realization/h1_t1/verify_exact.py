"""verify_exact.py: exact (over Q, sympy) verification that W has a first block of 4 new stages followed by a
down stage with W(4) = U != 0, at given rational nodes.  Independent of the V-reformulation: it works with
functionals on W1 = Q_1(W) and the definitions (stage functional f at node c with history g:
f((t-c)w) = 0, f(Jw) = g(w), g(Jw) + g(tw) = c g(w) for all w in W).
Construction: P = Q_1(U)^perp; per node c: K_c = L_c cap P, N_c = {f in E_c cap P: S f in R(K_c)};
basis: K_c, then a complement of K_c in N_c with histories in K_c; all orderings are tested.
usage: python3 -B verify_exact.py WFILE UFILE nodes(comma separated rationals)"""
import sys, json, itertools
import sympy as sp
t = sp.Symbol('t')
Wr = json.load(open(sys.argv[1])); Ur = json.load(open(sys.argv[2])); nodes = [sp.Rational(a) for a in sys.argv[3].split(',')]
P_ = lambda r: sum(sp.Rational(a) * t**(k + 1) for k, a in enumerate(r))
W = [P_(r) for r in Wr]; U = [P_(r) for r in Ur]
J = lambda p: sp.expand(sp.integrate(p, (t, 0, t)))
N = max(sp.Poly(p, t).degree() for p in W) + 1
vec = lambda p: sp.Matrix([sp.Poly(sp.expand(p), t).coeff_monomial(t**k) if p != 0 else 0 for k in range(1, N + 1)])
gens = W + [J(p) for p in W] + [sp.expand(t * p) for p in W]
G = sp.Matrix.hstack(*[vec(p) for p in gens])
B = G.columnspace(); Bm = sp.Matrix.hstack(*B); m = Bm.shape[1]; x = len(W)
assert sp.Matrix.hstack(*[vec(p) for p in W]).rank() == x
print('x', x, 'dim W1', m, 'b', m - x)
coords = lambda p: Bm.solve_least_squares(vec(p)) if True else None
def co(p):
    c = (Bm.T * Bm).LUsolve(Bm.T * vec(p)); assert Bm * c == vec(p), 'not in W1'; return c
CW = sp.Matrix.hstack(*[co(p) for p in W]).T; CJ = sp.Matrix.hstack(*[co(J(p)) for p in W]).T; CT = sp.Matrix.hstack(*[co(t * p) for p in W]).T
Qg = sp.Matrix.hstack(*[co(q) for u in U for q in (u, J(u), sp.expand(t * u))]).T
print('U in W:', sp.Matrix.hstack(*[vec(p) for p in W + U]).rank() == x, ' dim Q_1(U) =', Qg.rank(), ' dim U =', len(U))
nul = lambda M: sp.Matrix.hstack(*M.nullspace()) if M.nullspace() else sp.zeros(M.shape[1], 0)
P = nul(Qg); print('dim P =', P.shape[1], ' rank R on P =', (CW * P).rank())
def inter(A, Bb):
    if A.shape[1] == 0 or Bb.shape[1] == 0: return sp.zeros(A.shape[0], 0)
    Nn = nul(A.row_join(-Bb)); return sp.Matrix.hstack(*(A * Nn[:A.shape[1], :]).columnspace()) if Nn.shape[1] else sp.zeros(A.shape[0], 0)
basis = []
for c in nodes:
    Lc = nul(CJ.col_join(CT - c * CW)); Kc = inter(Lc, P)
    if Kc.shape[1] == 0: continue
    # N_c cap P: f in P with (T - cR) f = 0 and S f = R Kc y
    Mz = ((CT - c * CW) * P).row_join(sp.zeros(x, Kc.shape[1])).col_join((CJ * P).row_join(-CW * Kc))
    Z = nul(Mz); Nc = sp.Matrix.hstack(*(P * Z[:P.shape[1], :]).columnspace())
    print('node', c, 'dim K_c', Kc.shape[1], 'dim N_c cap P', Nc.shape[1])
    cur = Kc
    for j in range(Kc.shape[1]): basis.append((c, Kc[:, j]))
    for j in range(Nc.shape[1]):
        if cur.row_join(Nc[:, j]).rank() > cur.rank(): basis.append((c, Nc[:, j])); cur = cur.row_join(Nc[:, j])
print('basis (nodes):', [b[0] for b in basis])
def is_stage(f, c, M):
    """exists g in colspace(M) with S f = R g and g in G_c (S g + T g = c R g); f in E_c"""
    if ((CT - c * CW) * f) != sp.zeros(x, 1): return False
    if M.shape[1] == 0: return CJ * f == sp.zeros(x, 1)
    A = (CW * M).col_join((CJ + CT - c * CW) * M); rhs = (CJ * f).col_join(sp.zeros(x, 1))
    try: A.gauss_jordan_solve(rhs); return True
    except ValueError: return False
found = 0
for perm in itertools.permutations(range(len(basis))):
    if len(basis) != 5: break
    F = sp.Matrix.hstack(*[basis[i][1] for i in perm]); ok = True
    for i in range(5):
        if not is_stage(F[:, i], basis[perm[i]][0], F[:, :i]): ok = False; break
    if not ok: continue
    R4 = CW * F[:, :4]
    if R4.rank() != 4 or R4.row_join(CW * F[:, 4]).rank() != 4 or F.rank() != 5: continue
    found += 1
    if found == 1:
        print('VALID (exact): nodes', [basis[i][0] for i in perm])
        Wn = nul((CW * F[:, :4]).T); print('dim W(4) =', Wn.shape[1])
print('valid orderings (exact):', found)
