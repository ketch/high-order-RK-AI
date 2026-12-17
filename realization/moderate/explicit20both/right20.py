"""right20.py: the special right end (20 stages: opening, 12'-15', the free row of order 9, 16'-20') as a system in reversed
time, built with the Sys class of ../explicit20to22/real.py from the data of the 47-stage record (../explicit20b/data/s20_47_e2_1.json).
Positive control: dimensions u_j after 15 stages (+ free row) and after 20 stages.   python3 right20.py [hidden seed]"""
import sys, os, json, random
H = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(H, '..', 'explicit20to22'))
import openings as OP
from real import *
mp.mp.dps = 80
DATA = os.path.join(H, '..', 'explicit20b', 'data', 's20_47_e2_1.json')
def load(): return json.load(open(DATA))
def build(D, h, od=('w','p','p','w'), sw=False, stages=None, verbose=False):
    S, W = OP.build15(D['fam'], OP.root(D['fam'], float(D['par'])), h, od, sw, verbose); OP.row9(S, W)
    d15 = {j: len(S.U(j)) for j in range(5, 12)}
    for o, y, f in (stages if stages is not None else [(o, mpf(y), [mpf(t) for t in f]) for o, y, f in D['stages']]):
        y = next((c for c in S.c if abs(c-y) < mpf(10)**-50), y); S.stage(y, o, f)
    return S, W, d15
if __name__ == '__main__':
    D = load(); h = [mpf(t) for t in ('0.31','0.72','0.23','0.41','0.57')]
    for od in (('w','p','p','w'), ('w','p','w','p')):
        for sw in (False, True):
            try: S, W, d15 = build(D, h, od, sw)
            except (ValueError, AssertionError) as e: print(od, sw, "fails", repr(e)[:120]); continue
            print(od, sw, "u_j after 15 stages + free row:", d15, " after 20 stages:", {j: len(S.U(j)) for j in range(5, 12)}, "stages", S.n)

# ---- family of the kernel U(9) after 20' (section 3 of NOTES.md) ----
def admissible(S, o, x, same_tol=mpf(10)**-40):
    """basis (list of functionals of length o+1) of the nu with nu o J in M_(o-1), nu o (s-x) in the functionals of rows of order >= o-1
    that vanish at the earlier stages with node x"""
    T = S.avail(o-1); same = [k for k in range(S.n) if abs(S.c[k]-x) < same_tol]
    G = [list(t[0][:o]) for t in T]                          # functionals of the available rows, values on s^0..s^(o-1)
    if same:
        Y = null([[t[1][k] if k < len(t[1]) else mpf(0) for t in T] for k in same], len(T))
        Gs = [[mp.fsum(y[i]*G[i][d] for i in range(len(T))) for d in range(o)] for y in Y]
    else: Gs = G
    W = null(G, o) if G else [[mpf(1) if d == e else mpf(0) for d in range(o)] for e in range(o)]
    Ws = null(Gs, o) if Gs else [[mpf(1) if d == e else mpf(0) for d in range(o)] for e in range(o)]
    rowsJ = [[(w[d-1]/d if d >= 1 else mpf(0)) for d in range(o+1)] for w in W]            # w . fJ(nu) = sum_d w[d] nu[d+1]/(d+1)
    rowsT = [[(w[d-1] if d >= 1 else mpf(0)) - (x*w[d] if d < o else mpf(0)) for d in range(o+1)] for w in Ws]   # w . ft(nu,x)
    return null(rowsJ+rowsT, o+1), same
def coords(nu, B):
    x, fr = solve([[b[d] for b in B] for d in range(len(nu))], nu); assert not fr; return x
def u9proj(S, dR, j=9):
    """orthogonal projector onto U(j) after the substitution s -> s/dR (absolute units), flattened"""
    U = S.U(j); M = mp.matrix([[u[d]/dR**d for d in range(j+1)] for u in U]).T; Q, _ = mp.qr(M); Q = Q[:, :len(U)]; P = Q*Q.T
    return [P[a, b] for a in range(j+1) for b in range(a, j+1)]
