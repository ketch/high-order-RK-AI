"""Checker A of game_search2, claim 2: the 15-stage opening op20.json (exact, Q(k)(T), quintic(k) = 0, T^2 = disc(k)).

Own code. Computes exactly over Q(k)(T):
 - the field (quintic irreducible; disc(k) not a square in Q(k) via its norm);
 - A strictly lower triangular, A z = C z, equal-node pairs;
 - the closure S_j = span{(w(A,C) z, w(J,t) 1) : |w| <= j}, j <= KC; dim E_j; u_j = dim{q : (0, q) in S_j};
 - the order h_m of each stage: the largest j <= KC such that adding the coordinate of stage m does not raise
   the rank of S_j projected to (polynomial coordinates, stages 1..m) (R_j(m) > R_j(m-1));
and the same modulo P = 2147483579 with k -> k0, T -> T0, after checking that P is prime, quintic(k0) = 0 and
disc(k0) = T0^2 mod P.
usage: python chk_opening.py op20.json [KC]
"""
import sys, json, time
from flint import fmpq, fmpq_poly
import sympy as sp
from fields import NF, QX, Q2, red, rat_mod, poly_at

QUINT = [48, -346, 72, 723, -738, 216]
P = 2147483579; K0 = 516618248; T0 = 1541377708


def gen_closure(z, A, c, KC, ops):
    """exact closure; ops = (iszero, sub, mul, inv, zero, one, fromrat). Returns list per level of basis combined
    vectors (stage coords then poly coords), and dims."""
    iszero, sub, mul, inv, zero, one, fr = ops
    n = len(z)
    ncol = n + KC + 1
    ech = {}   # pivot -> normalized row

    def reduce(v):
        v = list(v)
        for j in range(ncol):
            if not iszero(v[j]) and j in ech:
                f = v[j]; r = ech[j]
                v = [a if iszero(b) else sub(a, mul(f, b)) for a, b in zip(v, r)]
        return v

    def add(v):
        w = reduce(v)
        piv = next((j for j in range(ncol) if not iszero(w[j])), None)
        if piv is None:
            return False
        iv = inv(w[piv]); w = [mul(x, iv) for x in w]
        ech[piv] = w
        return True

    pol0 = [fr(1)] + [fr(0)] * KC
    v0 = list(z) + pol0
    add(v0)
    levels = [[v0]]
    allbasis = [v0]
    stats = []
    prev = [v0]
    def record():
        r = len(ech); rx = sum(1 for p in ech if p < n)
        stats.append((rx, r - rx))   # dim E_j, u_j  (pivots in stage columns = dim of x-projection)
    record()
    for j in range(1, KC + 1):
        cur = []
        for v in prev:
            x, p = v[:n], v[n:]
            assert iszero(p[KC])
            xa = []
            for i in range(n):
                s = zero
                for l in range(i):
                    if not iszero(A[i][l]) and not iszero(x[l]):
                        s = s + mul(A[i][l], x[l])
                xa.append(s)
            pa = [fr(0)] + [mul(p[i], fr(fmpq(1, i + 1))) for i in range(KC)]
            xc = [mul(ci, xi) for ci, xi in zip(c, x)]
            pc = [fr(0)] + p[:KC]
            for w in (xa + pa, xc + pc):
                if add(w):
                    cur.append(w)
        prev = cur
        allbasis.extend(cur)
        levels.append(list(allbasis))
        record()
    return levels, stats


def echelon_pivots(rows, order, ops):
    """pivot columns (in the given column order) of the row space of rows."""
    iszero, sub, mul, inv, zero, one, fr = ops
    M = [[r[c] for c in order] for r in rows]
    piv = []
    row = 0
    ncol = len(order)
    for col in range(ncol):
        pr = next((i for i in range(row, len(M)) if not iszero(M[i][col])), None)
        if pr is None:
            continue
        M[row], M[pr] = M[pr], M[row]
        iv = inv(M[row][col])
        for i in range(row + 1, len(M)):
            if not iszero(M[i][col]):
                f = mul(M[i][col], iv)
                M[i] = [a if iszero(b) else sub(a, mul(f, b)) for a, b in zip(M[i], M[row])]
        piv.append(order[col]); row += 1
    return piv


def analyze(z, A, c, KC, ops, label):
    t0 = time.time()
    n = len(z)
    levels, stats = gen_closure(z, A, c, KC, ops)
    print(f"[{label}] closure done ({time.time()-t0:.1f}s)")
    print(f"[{label}] dim E_j, j = 0..{KC}: {[s[0] for s in stats]}")
    print(f"[{label}] u_j = dim U_j,  j = 0..{KC}: {[s[1] for s in stats]}")
    grows = {}   # (j, m) -> R_j(m) > R_j(m-1)
    for j in range(KC + 1):
        rows = levels[j]
        order = [n + d for d in range(j + 1)] + list(range(n))   # polynomial coordinates first, then stages
        rows = [r[:n] + r[n:n + j + 1] + [ops[4]] * (KC - j) for r in rows]
        piv = set(echelon_pivots(rows, order, ops))
        for m in range(n):
            grows[(j, m)] = m not in piv
    h = []
    for m in range(n):
        js = [j for j in range(KC + 1) if grows[(j, m)]]
        # check the set is an initial segment 0..h
        assert js == list(range(len(js))), f"stage {m+1}: levels with a new row {js} not an initial segment"
        h.append(max(js))
    print(f"[{label}] orders h_m (cap {KC}): {h}  ({time.time()-t0:.1f}s)")
    return h, stats


def main():
    D = json.load(open(sys.argv[1])); KC = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    q5 = fmpq_poly(QUINT)
    fac = q5.factor()
    print("quintic factorization over Q:", [(f.degree(), e) for f, e in fac[1]])
    assert len(fac[1]) == 1 and fac[1][0][0].degree() == 5
    Kk = NF(q5)
    assert not D['disc'][1]
    discp = fmpq_poly([fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s)) for s in D['disc'][0]])
    N = q5.resultant(discp)
    Ns = sp.Rational(int(fmpq(N).p), int(fmpq(N).q))
    Nn = Ns / sp.Integer(216) ** discp.degree()     # N_{Q(k)/Q}(disc(k)) = Res(quintic, disc) / lc^deg(disc)
    print("norm of disc(k): sign", sp.sign(Nn), "; a square in Q:", bool(Nn >= 0 and sp.sqrt(Nn).is_rational),
          "(not a square => disc(k) not a square in Q(k), Q(k)(T) a field)")
    L = QX(Kk, Kk.el(discp))

    def rat(s):
        return fmpq(*map(int, s.split('/'))) if '/' in s else fmpq(int(s))

    def conv(e):
        a = fmpq_poly([rat(s) for s in e[0]]); b = fmpq_poly([rat(s) for s in e[1]])
        return Q2(L, Kk.el(a), Kk.el(b))
    A = [[conv(x) for x in r] for r in D['A']]; c = [conv(x) for x in D['c']]; z = [conv(x) for x in D['z']]
    n = len(c)
    slt = all(A[i][j].iszero() for i in range(n) for j in range(i, n))
    Az = all((sum((A[i][j] * z[j] for j in range(i)), L.zero()) - c[i] * z[i]).iszero() for i in range(n))
    pairs = [(j + 1, i + 1) for i in range(n) for j in range(i) if (c[i] - c[j]).iszero()]
    print(f"stages {n}; strictly lower triangular {slt}; A z = C z {Az}; equal-node pairs {pairs}; c_1 = 0: {c[0].iszero()}")
    zeroL = L.zero()
    ops_ex = (lambda x: x.iszero(), lambda a, b: a - b, lambda a, b: a * b, lambda a: a.inv(), zeroL, L.one(),
              lambda q: L.el(fmpq(q)))
    h_ex, st_ex = analyze(z, A, c, KC, ops_ex, "exact")
    # modulo P
    print("P prime:", sp.isprime(P))
    print("quintic(k0) mod P:", poly_at(q5, K0, P), "; disc(k0) - T0^2 mod P:", (poly_at(discp, K0, P) - T0 * T0) % P)
    roots = [K0, T0]
    Am = [[red(x, P, roots) for x in r] for r in A]; cm = [red(x, P, roots) for x in c]; zm = [red(x, P, roots) for x in z]
    print("reduction mod P: all denominators prime to P (asserted in rat_mod)")
    Azm = all((sum(Am[i][j] * zm[j] for j in range(n)) - cm[i] * zm[i]) % P == 0 for i in range(n))
    print("mod P: A z = C z", Azm, "; c mod P:", cm)
    ops_m = (lambda x: x % P == 0, lambda a, b: (a - b) % P, lambda a, b: a * b % P, lambda a: pow(a, -1, P), 0, 1,
             lambda q: rat_mod(q, P))
    h_m, st_m = analyze(zm, Am, cm, KC, ops_m, "mod P")
    print("exact and mod P agree (orders, dim E_j, u_j):", h_ex == h_m and st_ex == st_m)


if __name__ == "__main__":
    main()
