"""Lift a warm-started modular play (warm.py result; fresh, repeated and special nodes) to the number field of the exact opening, and verify it there.

usage: python lift.py OPENING.json res.json [seed] [tries] [out.json]

Field: K = Q(k, T), quintic(k) = 0, T^2 = disc(k) (../checks/orders20_23_exact/exact_opening.py). K = Q(T) with
the minimal polynomial g of T (degree 10, a resultant), and k is written as a polynomial in T^2. All data of the
15-stage opening are converted to K; its play (orders and functionals, Lemma A of ../growth_measure/NOTES.md) is
computed over K by exact elimination and loaded into env_q.QState stage by stage (add_stage re-checks Lemma A).
The moves after the opening are replayed as in ../game_search/replay_q.py (fresh nodes: random small rationals;
repeated nodes: the node of the same stage; functionals: random small integer combinations). env_q.verify then
checks dim E_k, admissibility at k and A eta = C eta from (A, C, eta) alone, exactly over K.
"""
import sys, json, time
from fractions import Fraction as F
import sympy as sp
from flint import fmpq, fmpq_poly
import nf
import env_q
import qe
from env_q import QState, verify, rref_rows, solve, Jpoly, Tpoly, dot, Z, O

QUINT = [48, -346, 72, 723, -738, 216]
REAL = []


def field(disc):
    k, T = sp.symbols('k T')
    q5 = sum(sp.Integer(c) * k ** i for i, c in enumerate(QUINT))
    dk = sum(sp.Rational(c) * k ** i for i, c in enumerate(disc))
    g = sp.Poly(sp.resultant(q5, T ** 2 - dk, k), T)
    g = sp.Poly(g.monic(), T)
    fl = sp.factor_list(g.as_expr(), T)
    assert len(fl[1]) == 1 and fl[1][0][1] == 1, "minimal polynomial of T is not irreducible"
    # k as a polynomial in D = disc(k): powers of D modulo the quintic, in the basis 1, k, ..., k^4
    D = sp.Poly(dk, k).rem(sp.Poly(q5, k))
    pows = [sp.Poly(1, k)]
    for _ in range(4):
        pows.append((pows[-1] * D).rem(sp.Poly(q5, k)))
    M = sp.Matrix([[p.coeff_monomial(k ** i) for p in pows] for i in range(5)])
    sol = M.solve(sp.Matrix([0, 1, 0, 0, 0]))         # k = sum sol_i D^i = sum sol_i T^(2i)
    kT = [fmpq(0)] * 9
    for i in range(5):
        r = sp.Rational(sol[i]); kT[2 * i] = fmpq(int(r.p), int(r.q))
    gco = [sp.Rational(c) for c in reversed(g.all_coeffs())]
    gq = fmpq_poly([fmpq(int(c.p), int(c.q)) for c in gco])
    return gq, fmpq_poly(kT)


def conv_factory(kpoly):
    kk = nf.NF(kpoly)
    Tg = nf.gen()
    def poly_in_k(cs):
        r = nf.to_nf(fmpq(0))
        for c in reversed(cs):
            c = F(c)
            r = r * kk + fmpq(c.numerator, c.denominator)
        return r
    return lambda e: poly_in_k(e[0]) + poly_in_k(e[1]) * Tg


def play_exact(A, c, z, K):
    """orders and functionals over the field (same algorithm as transfer.play_mod)."""
    n = len(c); L = K + 1
    pol0 = [O] + [Z] * K
    basis = []
    rows = []
    cur = [(pol0, z)]
    for lev in range(K + 1):
        nxt = []
        for pol, col in cur:
            v = list(col) + list(pol)
            r0 = len(rref_rows(rows, n + L)[1]) if rows else 0
            if len(rref_rows(rows + [v], n + L)[1]) > r0:
                rows.append(v); basis.append((lev, pol, col)); nxt.append((pol, col))
        if lev == K:
            break
        cur = []
        for pol, col in nxt:
            cur.append((Jpoly(pol[:L - 1], L), [dot(A[i][:i], col[:i]) for i in range(n)]))
            cur.append((Tpoly(pol[:L - 1], Z, L), [c[i] * col[i] for i in range(n)]))
    piv_stage = []
    for j in range(K + 1):
        M = [list(b[1][:j + 1]) + list(b[2]) for b in basis if b[0] <= j]
        R, pv = rref_rows(M, j + 1 + n)
        assert sum(1 for x in pv if x <= j) == j + 1
        piv_stage.append(set(x - (j + 1) for x in pv if x > j))
    h = []
    for m in range(n):
        js = [j for j in range(K + 1) if m in piv_stage[j]]
        h.append(min(js) - 1 if js else K)
    nus = []
    for m in range(n):
        H = h[m]
        M = [list(b[1][:H + 1]) + list(b[2]) for b in basis if b[0] <= H]
        x = solve([r[:H + 1 + m] for r in M], [-r[H + 1 + m] for r in M], H + 1 + m)
        assert x is not None
        nus.append([-v for v in x[:H + 1]])
    return h, nus


def main():
    a = sys.argv
    D = json.load(open(a[1])); src = json.load(open(a[2]))
    seed = int(a[3]) if len(a) > 3 else 0
    tries = int(a[4]) if len(a) > 4 else 20
    out = a[5] if len(a) > 5 else None
    t0 = time.time()
    g, kpoly = field(D['disc'][0])
    nf.MOD = g; env_q.NFMODE = True
    print("K = Q[T]/(g), g =", g, flush=True)
    T_ = sp.Symbol('T')
    gs = sp.Poly([sp.Rational(int(x.p), int(x.q)) for x in reversed(g.coeffs())], T_)
    global REAL
    REAL = list(gs.real_roots())
    print("real roots of g (real embeddings of K):", [sp.N(r, 8) for r in REAL], flush=True)
    conv = conv_factory(kpoly)
    # check: quintic(k) = 0 and T^2 = disc(k) in K
    kk = nf.NF(kpoly)
    qv = nf.to_nf(fmpq(0))
    for cc in reversed(QUINT):
        qv = qv * kk + fmpq(cc)
    assert qv == 0
    A = [[conv(x) for x in r] for r in D['A']]; c = [conv(x) for x in D['c']]; z = [conv(x) for x in D['z']]
    n0 = len(c)
    k = src['k']
    h, nus = play_exact(A, c, z, k)
    print(f"opening over K: {n0} stages, orders {h} ({time.time()-t0:.1f}s)", flush=True)
    S = QState(k, seed)
    S.to_nf()
    assert c[0] == 0
    for m in range(1, n0):
        H = min(h[m], k)
        if not S.add_stage(c[m], H, nus[m][:H + 1], extend=False):
            raise RuntimeError(f"opening stage {m+1}: Lemma A fails over K")
    print(f"opening loaded ({time.time()-t0:.1f}s)", flush=True)
    nodesP = src['nodes']
    moves = [m for m in src['log'] if m[0] == 'chain']
    for mv in moves:
        _, yP, m, H, Lc, kind = mv
        ok = False
        for t in range(tries):
            if kind == 'rep':
                y = S.c[nodesP.index(yP)]
            elif kind == 'fresh':
                while True:
                    y = nf.to_nf(fmpq(S.rnd.randint(1, 60), S.rnd.randint(1, 7)))
                    if y not in S.c:
                        break
            elif kind == 'spec':
                ys = S.special_nodes(m, H)          # env_q.special_nodes_nf: a root in K of a degree-1 locus
                if not ys:
                    g2 = S.last_special_poly_nf
                    print(f"  move {mv[2:]}: no special node in the field (locus degree {len(g2) - 1})", flush=True)
                    if len(g2) == 3 and qe.D is None:
                        # irreducible quadratic y^2 + a y + b over K: adjoin s = sqrt(a^2/4 - b)
                        a_, b_ = g2[1] * g2[2].inv(), g2[0] * g2[2].inv()
                        qe.D = a_ * a_ * fmpq(1, 4) - b_
                        vals = [float(sp.N(sum(sp.Rational(int(cc.p), int(cc.q)) * rr ** i for i, cc in enumerate(qe.D.p.coeffs())), 30)) for rr in REAL]
                        print(f"  quadratic extension K(s), s^2 = D; D at the real embeddings of K: {['%.3g' % v for v in vals]}", flush=True)
                        qe.convert_state(S)
                        nodesP_ext = True
                        y = qe.gen() - a_ * fmpq(1, 2)
                        ys2 = [y, -qe.gen() - a_ * fmpq(1, 2)]
                        T = None
                        for y in ys2:
                            T = S.copy()
                            if T.chain(y, m, H, Lc):
                                break
                            T = None
                        if T is not None:
                            S = T; ok = True
                            break
                    break
                y = ys[0]
            else:
                raise RuntimeError(f"move kind {kind} not supported in lift.py")
            T = S.copy()
            if T.chain(y, m, H, Lc):
                S = T; ok = True
                break
        if not ok:
            print("move failed over K:", mv, flush=True)
            sys.exit(1)
        print(f"  move {mv[2:]} done, {S.n} stages ({time.time()-t0:.1f}s)", flush=True)
    dimE, adm, aeta = verify(S)
    print(f"k {k} stages {S.n} (mod P: {src['stages']}) over K: dimE {dimE} admissible {adm} Aeta=Ceta {aeta} "
          f"orders {S.h} time {time.time()-t0:.1f}s", flush=True)
    if out:
        ser = (lambda x: [str(qe.lift(x).u.p), str(qe.lift(x).v.p)]) if qe.D is not None else (lambda x: str(x.p))
        json.dump({"k": k, "stages": S.n, "field": str(g), "k_in_T": str(kpoly),
                   "extension_D": None if qe.D is None else str(qe.D.p),
                   "c": [ser(x) for x in S.c], "eta": [ser(x) for x in S.eta],
                   "A": [[ser(x) for x in r] for r in S.A], "orders": S.h,
                   "verify": [dimE, adm, aeta]}, open(out, "w"))


if __name__ == "__main__":
    main()
