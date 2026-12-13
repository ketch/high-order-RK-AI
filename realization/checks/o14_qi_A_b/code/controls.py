"""Positive and negative controls for N3 Lemmas 1, 2 on genuine 12-stage halves over F_q.

  python3 controls.py Q1,Q2,... STATES [HALVESDIR]

Halves are built by halves.py of realization/checks/order14_lower_closed (imported read-only; HALVESDIR defaults to
that folder): enumeration of the stage functionals and stage-by-stage construction of A, C.  Everything else
(dimensions, the classification type A / type B, the left data, the row model, the lemma checks) is own code.
Each half H is put at the RIGHT end of the 24-stage tableau (H = the reflected right half).
"""
import sys, os, random
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from fq import Fq, KC
from lemmas import Half, LeftData, ann, quad_roots, testB_ends, testB_gb

S = [9, 10, 11]           # H's stages 10', 11', 12' (0-based) = left stages 15, 14, 13


def classify(F, H):
    """own dimension checks; returns (ok_for_type_B, type) with type in 'A', 'B', or a reason"""
    dims = [len(H.Fk(k)[0]) for k in range(2, 8)]
    piv = H.pivF(7)
    u6, u7 = H.Up(6, 12), H.Up(7, 12)
    Kin = F.rank([F.pad(v, 8) for v in u7] + [F.pad(KC, 8)]) == len(u7)
    u59, u511 = H.Up(5, 9), H.Up(5, 11)
    if dims != [1, 2, 3, 5, 7, 9] or piv != list(range(2, 11)) or len(u6) != 2 or len(u7) != 5 or not Kin or len(u59) != 2:
        return None, 'dims %s piv %s U6 %d U7 %d K %s U5(9) %d' % (dims, piv[-1:], len(u6), len(u7), Kin, len(u59))
    return u6, u7, ('B' if not u511 else 'A')


def block(F, H):
    """S-block of H: Z, A^2, [C,A], rank, nodes, double node"""
    q = F.q
    A = [[H.A[i][j] for j in S] for i in S]
    C = [H.C[i] for i in S]
    n = 3
    A2 = [[sum(A[i][k] * A[k][j] for k in range(n)) % q for j in range(n)] for i in range(n)]
    CA = [[(C[i] - C[j]) * A[i][j] % q for j in range(n)] for i in range(n)]      # [C, A]
    Z = [[(A2[i][j] - CA[i][j]) % q for j in range(n)] for i in range(n)]
    coupled = [(i, j) for i in range(n) for j in range(n) if A[i][j]]
    dn = {C[i] for i, j in coupled}
    return dict(Zzero=not any(map(any, Z)), A2zero=not any(map(any, A2)), CAzero=not any(map(any, CA)),
                Anonzero=bool(coupled), rank=F.rank(A) if coupled else 0, nodes=C, A=A,
                double=(dn.pop() if len(dn) == 1 else None), allequal=len(set(C)) == 1)


def full_Z_columns(F, H):
    """Z x = 0 for the columns x of E_5 that vanish on stages 1..9 of H (N2 Lemma 1 in H's frame)"""
    q = F.q
    n = 12
    # columns of E_5 vanishing on 1..9: rref [col(1..9) | col]
    rows = [v[:9] + v for l, p, v in H.words if l <= 5]
    R, pv = F.rref(rows)
    X = [r[9:] for r, p in zip(R, pv) if p >= 9]
    A, C = H.A, H.C
    def Am(x): return [sum(A[i][j] * x[j] for j in range(i)) % q for i in range(n)]
    def Cm(x): return [c * a % q for c, a in zip(C, x)]
    ok = all(not any((a - b + c) % q for a, b, c in zip(Am(Am(x)), Cm(Am(x)), Am(Cm(x)))) for x in X)
    return ok, len(X)


def run_half(F, H, u6, u7, rnd, st, out, ex):
    q = F.q
    # left data from all cuts
    U7L = ann(F, u6, 7)
    UL = ann(F, u7, 6)
    out['dim U, U_7 = %d, %d' % (len(UL), len(U7L))] += 1
    D = LeftData(F, UL, U7L)               # asserts U + tU + JU + <K> inside U_7
    # row model: rho_f for f in U_7 (words <= 6) and f in U (words <= 7)
    r7 = [H.rho(f, 6) for f in D.U7]
    rU = [H.rho(f, 7) for f in D.U]
    rK = H.rho(F.pad(KC, 8), 6)
    assert all(a == 0 for a in rK[1:]) and rK[0], 'rho_K is not a multiple of e_1\''
    for f, r in zip(D.U, rU):
        rJ = H.rho(F.J(f), 6)
        rt = H.rho(F.T(f), 6)
        assert rJ == [sum(r[i] * H.A[i][j] for i in range(12)) % q for j in range(12)], 'rho_{Jf} != rho_f A'
        assert rt == [r[j] * (1 - H.C[j]) % q for j in range(12)], 'rho_{tf} != rho_f (I - C)'
    out['row model: rho_f exists, unique; rho_K ~ e_1; rho_{Jf}, rho_{tf} correct'] += 1
    # the block
    b = block(F, H)
    zx, nx = full_Z_columns(F, H)
    assert nx == 2
    out['Z x = 0 for the two columns of E_5 vanishing on 1..9: %s' % zx] += 1
    out['block: Z=0 %s, A^2=0 %s, [C,A]=0 %s, A!=0 %s, rank %d, all nodes equal %s' % (
        b['Zzero'], b['A2zero'], b['CAzero'], b['Anonzero'], b['rank'], b['allequal'])] += 1
    xp = b['double']
    assert xp is not None
    zp = [c for c in b['nodes'] if c != xp]
    zp = zp[0] if zp else xp
    ytrue = (1 - xp) % q                    # x~ = 1 - x'
    # pi: U_7 -> S (left frame), kernel and injectivity on U
    P7 = [[r[i] for i in S] for r in r7]
    out['pi: rank on U_7 %d, rank on U %d' % (F.rank(P7), F.rank([[r[i] for i in S] for r in rU]))] += 1
    kerpi = F.lker(P7)                      # coefficient vectors (in the rref basis of U_7) with pi = 0
    kerpolys = [F.lin(*[(a, f) for a, f in zip(v, D.U7)]) for v in kerpi]
    out['ker pi has dim %d and contains K: %s' % (len(kerpi), F.rank([F.pad(v, 8) for v in kerpolys] + [D.K]) == len(kerpi))] += 1
    # Lemma 1
    Q = D.quad()
    out['q identically 0: %s' % (not any(Q))] += 1
    out['LEMMA 1: q(1-x\') = 0: %s' % (F.peval(Q, ytrue) == 0)] += 1
    if F.peval(Q, ytrue):
        ex.append(('Lemma 1 FAILS', st, q, Q, ytrue))
    # negative: simple node
    if zp != xp:
        out['neg: q(1-z\') != 0 (simple node): %s' % (F.peval(Q, (1 - zp) % q) != 0)] += 1
    roots = quad_roots(F, Q) or []
    out['roots of q: %d distinct; double root: %s' % (len(roots), len(roots) == 1 and Q[2] % q != 0)] += 1
    # Lemma 2 at the true root
    N = F.lker(D.rows5(ytrue))
    kinds = []
    vecs = list(N)
    for _ in range(3):
        cf = [rnd.randrange(q) for _ in N]
        vecs.append([sum(c_ * v[i] for c_, v in zip(cf, N)) % q for i in range(5)])
    for a in vecs:
        if not any(a):
            continue
        us, up = D.us_up(a)
        assert not F.iszero(us), 'u_s = 0 for a nonzero relation'
        ci = D.cond_i(us, up)
        if not ci:
            ex.append(('Lemma 2 (i) FAILS for some relation', st, q, len(N)))
        out['strengthened (i): holds for every relation at x~: %s' % ci] += 1
        if F.iszero(up):
            kinds.append('up=0')
            # u_p = 0 means K/(t-x~) in U (testP-like), check
            out['u_p = 0 -> (t-x~) u_s ~ K: %s' % (F.rank([F.pad(F.shift(us, ytrue), 8), D.K]) == 1)] += 1
            continue
        par = F.rank([us, up]) == 1
        kinds.append('par' if par else 'ind')
        if par:
            ws = list(D.U) + [F.lin((rnd.randrange(q), D.U[0]), (rnd.randrange(q), D.U[1])) for _ in range(3)]
            c2 = all(D.cond_ii_w(us, w) for w in ws)
            cj = D.cond_ii_joint(us)
            out['parallel: (ii) for w in U %s, joint (ii) %s, kernel dim %d' % (c2, cj, len(N))] += 1
            if not (c2 and cj):
                ex.append(('Lemma 2 (ii) FAILS', st, q, len(N)))
    out['LEMMA 2 at x~: kernel dim %d, basis kinds %s' % (len(N), ','.join(sorted(set(kinds[:len(N)]))))] += 1
    if len(N) == 1 and kinds[0] != 'up=0':
        us, up = D.us_up(N[0])
        v = D.cond_i(us, up) if kinds[0] == 'ind' else all(D.cond_ii_w(us, w) for w in D.U)
        out['LEMMA 2 at x~ (kernel a line, u_p != 0): condition of the lemma holds: %s' % v] += 1
    if len(N) != 1 or kinds[0] == 'up=0':
        ex.append(('EXAMINE at x~ (info)', st, q, len(N), kinds))
    # negative: the other root
    for y in roots:
        if y == ytrue:
            continue
        N2 = F.lker(D.rows5(y))
        if len(N2) != 1:
            out['neg: other root: kernel dim %d' % len(N2)] += 1
            continue
        us, up = D.us_up(N2[0])
        if F.iszero(up):
            out['neg: other root: u_p = 0'] += 1
            continue
        v = D.cond_i(us, up) if F.rank([us, up]) == 2 else all(D.cond_ii_w(us, w) for w in D.U)
        out['neg: other root: Lemma 2 condition holds: %s' % v] += 1
    # transcriptions of the implemented tests
    tb = testB_ends(D)
    out['ends/p4lib testB recognizes (some True): %s' % any(v is True for v in tb)] += 1
    out['ends/p4lib testB verdicts %s' % sorted(map(str, tb))] += 1
    if not any(v is True for v in tb) and all(v is False for v in tb):
        ex.append(('ends testB REJECTS a genuine half', st, q, tb))
    g = testB_gb(D)
    out['gb/check.py logic: %s' % g] += 1
    if g == 'excluded':
        ex.append(('gb logic EXCLUDES a genuine half', st, q))


def run_typeA(F, H, u6, u7, out):
    """negative control: left data of a genuine type-A half put at the right; testB as implemented"""
    U7L = ann(F, u6, 7)
    UL = ann(F, u7, 6)
    try:
        D = LeftData(F, UL, U7L)
    except AssertionError as e:
        out['typeA: left data inconsistent: %s' % e] += 1
        return
    tb = testB_ends(D)
    b = block(F, H)
    tag = 'typeA (U_5(11) != 0; block Z=0 %s, A^2=0 %s, [C,A]=0 %s, rank %d)' % (b['Zzero'], b['A2zero'], b['CAzero'], b['rank'])
    out[tag + ': ends/p4lib testB verdicts %s' % sorted(map(str, tb))] += 1
    out[tag + ': gb logic %s' % testB_gb(D)] += 1


def main():
    qs = [int(x) for x in sys.argv[1].split(',')]
    states = sys.argv[2].split(',')
    hdir = sys.argv[3] if len(sys.argv) > 3 else os.path.join(HERE, '..', '..', 'order14_lower_closed')
    sys.path.insert(0, hdir)
    import halves
    rnd = random.Random(11)
    out = Counter()
    ex = []
    for q in qs:
        F = Fq(q)
        hF = halves.Fq(q)
        for st in states:
            nB = nA = 0
            for r in halves.enumerate_half(hF, st):
                if r[0] == 'dimV':
                    continue
                par, N9, N7, Qq, x, z, p1, ph, V, c = r
                T = halves.build(hF, st, par, N9, N7, Qq, p1, ph, x, z, c, random.Random(1))
                if isinstance(T, str):
                    continue
                A, C = T
                H = Half(F, A, C)
                cl = classify(F, H)
                if cl[0] is None:
                    out['skipped: ' + cl[1]] += 1
                    continue
                u6, u7, ty = cl
                if ty == 'A':
                    nA += 1
                    run_typeA(F, H, u6, u7, out)
                    continue
                nB += 1
                out['type B halves, state %s' % st] += 1
                run_half(F, H, u6, u7, rnd, st, out, ex)
            print('q', q, 'state', st, 'type B', nB, 'type A', nA, flush=True)
    for k in sorted(out):
        print('%6d  %s' % (out[k], k))
    print('problems:', len(ex))
    for e in ex[:20]:
        print('  ', e)


if __name__ == '__main__':
    main()
