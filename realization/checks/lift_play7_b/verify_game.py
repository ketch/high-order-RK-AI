"""Independent exact verifier (checker B) for plays of the distinct-node one-end game.

Written from the definition only (growth_measure/NOTES.md Section 1 and the checker's brief):
  P_j = polynomials of degree <= j, J = integration from 0, t = multiplication by t.
  Initially U_j = P_j (j = 0..k).
  A move (x, H, nu): nu a functional on P_H that kills W_x(H) = J U_(H-1) + (t - x) U_(H-1)
  and does not kill U_H; then U_j <- U_j cap ker(nu|P_j) for j <= H.  Nodes distinct.
  d_j = number of moves with order H < j.  Goal: U_k = 0.

Functionals are read as nu(t^i) = nu[i] (the format stated in the author's files).
Arithmetic: exact, over Q (python-flint fmpq, or fractions.Fraction with --frac) or over
K = Q(a), a a root of an irreducible quadratic (elements c0 + c1 a, written out by hand below).

Usage: python verify_game.py FILE KEY [--frac] [--nrand N]
"""
import json
import random
import sys

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)  # the k = 10 play has integers with thousands of digits

USE_FRAC = "--frac" in sys.argv
if USE_FRAC:
    from fractions import Fraction as QQ

    def q_from_str(s):
        return QQ(s)
else:
    from flint import fmpq as QQ

    def q_from_str(s):
        s = s.strip()
        if "/" in s:
            n, d = s.split("/")
            return QQ(int(n), int(d))
        return QQ(int(s))


def fail(msg):
    print("FAIL:", msg, flush=True)
    sys.exit(1)


class KField:
    """Q(a) with g0 + g1 a + g2 a^2 = 0, i.e. a^2 = s + r a."""

    def __init__(self, g):
        g0, g1, g2 = g
        if g2 == 0:
            fail("field polynomial not quadratic")
        self.r = -g1 / g2
        self.s = -g0 / g2
        self.disc = g1 * g1 - 4 * g0 * g2

    def el(self, c0, c1=None):
        return KElt(self, QQ(c0) if not isinstance(c0, type(QQ(0))) else c0,
                    QQ(0) if c1 is None else c1)


class KElt:
    __slots__ = ("F", "a0", "a1")

    def __init__(self, F, a0, a1):
        self.F, self.a0, self.a1 = F, a0, a1

    def _c(self, o):
        if isinstance(o, KElt):
            return o
        return KElt(self.F, QQ(o), QQ(0))

    def __add__(self, o):
        o = self._c(o)
        return KElt(self.F, self.a0 + o.a0, self.a1 + o.a1)

    __radd__ = __add__

    def __sub__(self, o):
        o = self._c(o)
        return KElt(self.F, self.a0 - o.a0, self.a1 - o.a1)

    def __rsub__(self, o):
        return self._c(o) - self

    def __neg__(self):
        return KElt(self.F, -self.a0, -self.a1)

    def __mul__(self, o):
        o = self._c(o)
        p0 = self.a0 * o.a0
        p1 = self.a0 * o.a1 + self.a1 * o.a0
        p2 = self.a1 * o.a1
        # a^2 = s + r a
        return KElt(self.F, p0 + p2 * self.F.s, p1 + p2 * self.F.r)

    __rmul__ = __mul__

    def inv(self):
        # conjugate a' = r - a; u * conj(u) = a0^2 + a0 a1 r - a1^2 s  (since a a' = -s)
        F = self.F
        n = self.a0 * self.a0 + self.a0 * self.a1 * F.r - self.a1 * self.a1 * F.s
        if n == 0:
            fail("division by zero (or zero divisor) in K")
        return KElt(F, (self.a0 + self.a1 * F.r) / n, -self.a1 / n)

    def __truediv__(self, o):
        return self * self._c(o).inv()

    def iszero(self):
        return self.a0 == 0 and self.a1 == 0

    def __eq__(self, o):
        return (self - o).iszero()

    def __hash__(self):
        return hash((self.a0, self.a1))

    def __repr__(self):
        return "(%s + %s a)" % (self.a0, self.a1)


def iszero(v):
    return v.iszero() if isinstance(v, KElt) else v == 0


def rref(rows, n):
    """Reduced row echelon form of the span of `rows` (vectors of length n). Returns list of rows."""
    M = [list(r) for r in rows]
    out = []
    piv_cols = []
    r0 = 0
    for c in range(n):
        p = None
        for i in range(r0, len(M)):
            if not iszero(M[i][c]):
                p = i
                break
        if p is None:
            continue
        M[r0], M[p] = M[p], M[r0]
        inv = 1 / M[r0][c] if not isinstance(M[r0][c], KElt) else M[r0][c].inv()
        M[r0] = [v * inv for v in M[r0]]
        for i in range(len(M)):
            if i != r0 and not iszero(M[i][c]):
                f = M[i][c]
                M[i] = [a - f * b for a, b in zip(M[i], M[r0])]
        piv_cols.append(c)
        r0 += 1
        if r0 == len(M):
            break
    return M[:r0]


def rank(rows, n):
    return len(rref(rows, n))


def apply_nu(nu, v, H):
    s = 0 * v[0]
    for i in range(H + 1):
        if not iszero(nu[i]) and not iszero(v[i]):
            s = s + nu[i] * v[i]
    return s


def Jop(v, zero):
    n = len(v)
    w = [zero] * n
    for i in range(n - 1):
        w[i + 1] = v[i] / (i + 1)
    if not iszero(v[n - 1]):
        fail("J applied to a vector of top degree")
    return w


def tminus(v, x, zero):
    n = len(v)
    w = [zero] * n
    for i in range(n):
        w[i] = w[i] - x * v[i]
        if i + 1 < n:
            w[i + 1] = v[i]
        elif not iszero(v[i]):
            fail("t applied to a vector of top degree")
    return w


def W_basis(U, H, x, zero):
    if H == 0:
        return []
    rows = []
    for u in U[H - 1]:
        rows.append(Jop(u, zero))
        rows.append(tminus(u, x, zero))
    return rows


def main():
    fn, key = sys.argv[1], sys.argv[2]
    nrand = 4
    if "--nrand" in sys.argv:
        nrand = int(sys.argv[sys.argv.index("--nrand") + 1])
    D = json.load(open(fn))
    play = D["results"][0][key]
    quad = "field_poly" in D
    if quad:
        g = [q_from_str(s) for s in D["field_poly"]]
        F = KField(g)
        disc = F.disc
        print("field polynomial g0,g1,g2 =", g)
        print("discriminant g1^2 - 4 g0 g2 =", disc, " (> 0: %s)" % (disc > 0))
        # irreducible over Q iff the discriminant is not the square of a rational
        num, den = disc.p if not USE_FRAC else disc.numerator, disc.q if not USE_FRAC else disc.denominator
        num, den = int(num), int(den)
        from math import isqrt
        sq = num >= 0 and isqrt(num) ** 2 == num and isqrt(den) ** 2 == den
        print("discriminant a rational square: %s" % sq)
        if disc <= 0 or sq:
            fail("field is not real quadratic")

        def conv(s):
            c = [q_from_str(z) for z in s]
            if len(c) > 2:
                fail("scalar with more than 2 coordinates")
            return KElt(F, c[0], c[1] if len(c) > 1 else QQ(0))
        zero = KElt(F, QQ(0), QQ(0))
        one = KElt(F, QQ(1), QQ(0))
    else:
        conv = q_from_str
        zero, one = QQ(0), QQ(1)

    k = len(play[0][2]) - 1
    n = k + 1
    print("file %s key %s: %d moves, k = %d (functionals of length %d)" % (fn, key, len(play), k, n))
    for mv in play:
        if len(mv[2]) != n:
            fail("functional length differs")

    # state: U[j] = RREF basis (vectors of length n, polynomials of degree <= j)
    U = []
    for j in range(n):
        U.append([[one if i == m else zero for i in range(n)] for m in range(j + 1)])

    def dims():
        return [len(U[j]) for j in range(n)]

    rng = random.Random(12345)
    nodes = []
    orders = []
    stage_info = []
    for st, (xs, H, nus) in enumerate(play, start=1):
        x = conv(xs)
        nu = [conv(s) for s in nus]
        if not (0 <= H <= k):
            fail("stage %d: order %d out of range" % (st, H))
        for i in range(H + 1, n):
            if not iszero(nu[i]):
                fail("stage %d: nu has nonzero entry nu(t^%d) beyond P_H" % (st, i))
        for y in nodes:
            if (x - y) == zero if quad else x == y:
                fail("stage %d: node repeated" % st)
        d_before = dims()
        # invariants (sanity): U_(j-1) subset U_j, J U_(j-1) and t U_(j-1) subset U_j
        Wb = W_basis(U, H, x, zero)
        dW = rank(Wb, n)
        uH = len(U[H])
        # W subset U_H?
        if rank(U[H] + Wb, n) != uH:
            fail("stage %d: W_x(H) not contained in U_H (invariant broken)" % st)
        # nu kills W
        for w in Wb:
            if not iszero(apply_nu(nu, w, H)):
                fail("stage %d: nu does not kill W_x(H)" % st)
        # nu does not kill U_H
        if all(iszero(apply_nu(nu, u, H)) for u in U[H]):
            fail("stage %d: nu kills U_H" % st)
        # generic rank of W_y(H) over Q(y) (or K(y)): rank at random rational y is a lower bound,
        # dim U_H an upper bound (W_y(H) subset U_H for every y).
        rr = []
        for _ in range(nrand):
            ys = str(rng.randint(-10 ** 6, 10 ** 6)) + "/" + str(rng.randint(1, 10 ** 6))
            y = conv([ys]) if quad else conv(ys)
            rr.append(rank(W_basis(U, H, y, zero), n))
        rgen_lb = max(rr) if rr else 0
        # update
        for j in range(H + 1):
            vals = [apply_nu(nu, u, j) for u in U[j]]
            p = None
            for i, v in enumerate(vals):
                if not iszero(v):
                    p = i
                    break
            if p is None:
                continue
            piv = U[j][p]
            vp = vals[p]
            new = []
            for i, u in enumerate(U[j]):
                if i == p:
                    continue
                if iszero(vals[i]):
                    new.append(u)
                else:
                    f = vals[i] / vp
                    new.append([a - f * b for a, b in zip(u, piv)])
            U[j] = rref(new, n)
        d_after = dims()
        cut = [j for j in range(n) if d_after[j] < d_before[j]]
        for j in range(n):
            if d_before[j] - d_after[j] not in (0, 1):
                fail("stage %d: dim dropped by more than 1" % st)
        interval = (cut == list(range(cut[0], cut[-1] + 1))) if cut else False
        nodes.append(x)
        orders.append(H)
        special = dW < rgen_lb
        gen_slack_exact = (rgen_lb == uH)
        info = dict(stage=st, H=H, x=xs, dimU_H=uH, dimW=dW, slack=uH - dW, rank_random=rr,
                    gen_slack_ub=uH - rgen_lb, gen_slack_exact_zero=gen_slack_exact,
                    special=special, cut=(cut[0], cut[-1]) if cut else None, interval=interval,
                    dims_after=d_after)
        stage_info.append(info)
        xshow = xs if isinstance(xs, str) else ("[%s]" % ", ".join(z[:30] + ("..." if len(z) > 30 else "") for z in xs))
        print("stage %2d  x=%s  H=%d  dimU_H=%d dimW=%d slack=%d  rank W at random y: %s -> generic slack %s  %s cut=%s%s  dims=%s"
              % (st, xshow, H, uH, dW, uH - dW, rr,
                 ("= 0 [exact]" if gen_slack_exact else "<= %d" % (uH - rgen_lb)),
                 "SPECIAL" if special else "",
                 info["cut"], "" if interval else " (NOT AN INTERVAL)", d_after), flush=True)

    # final checks
    if len(U[k]) != 0:
        fail("U_k != 0 at the end (dim %d)" % len(U[k]))
    d = [sum(1 for H in orders if H < j) for j in range(k + 1)]
    print("number of stages:", len(play))
    print("U_k = 0: True;  final dims of U_j:", dims())
    print("d = (d_0, ..., d_k) =", tuple(d))
    print("orders:", orders)
    print("special stages (rank of W at node < rank at a random y):", [s["stage"] for s in stage_info if s["special"]])
    print("ALL CHECKS PASSED")


if __name__ == "__main__":
    main()
