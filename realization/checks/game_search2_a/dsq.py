"""Is D a square in K = Q[x]/(g)?  (checker A of game_search2)

For g even (K = Q(k)(T), Q(k) = Q(T^2) of degree 5, T^2 in Q(k)) and D in Q(T^2):
sqrt(D) = a + b T (a, b in Q(k)) gives 2ab = 0, so sqrt(D) in K iff D or D*T^2 is a square in Q(k).
An element a of Q(k) is a square there iff m(y^2) has a factor of degree <= 5, m = minimal polynomial of a
over Q (degree 5 here; the characteristic polynomial of a in K is m^2).
In general (D not in a proper subfield), the norm test is used: N(D) not a square in Q => D not a square.
usage: python dsq.py LIFT.json
"""
import sys, json
from flint import fmpq, fmpq_poly, fmpq_mat
import sympy as sp
from fields import parse_poly


def charpoly_in_K(a, g):
    n = g.degree()
    cols = []
    for i in range(n):
        v = (a * fmpq_poly([0] * i + [1])) % g
        cs = v.coeffs()
        cols.append([cs[j] if j < len(cs) else 0 for j in range(n)])
    return fmpq_mat(n, n, [cols[j][i] for i in range(n) for j in range(n)]).charpoly()


def d_nonsquare(g, D, log=print):
    N = g.resultant(D)
    Ns = sp.Rational(int(fmpq(N).p), int(fmpq(N).q))
    sq = bool(Ns >= 0 and sp.sqrt(Ns).is_rational)
    log(f"norm of D: sign {sp.sign(Ns)}, a square in Q: {sq}")
    if not sq:
        log("so D is not a square in K")
        return True
    even = all(c == 0 for c in g.coeffs()[1::2]) and all(c == 0 for c in D.coeffs()[1::2])
    if not even:
        log("norm is a square and D not in Q(T^2): undecided")
        return False
    res = True
    for name, a in (("D", D), ("D*T^2", (D * fmpq_poly([0, 0, 1])) % g)):
        fa = charpoly_in_K(a, g).factor()
        if not (len(fa[1]) == 1 and fa[1][0][1] == 2 and fa[1][0][0].degree() == 5):
            log(f"{name}: unexpected characteristic polynomial {[(f.degree(), e) for f, e in fa[1]]}")
            return False
        cs = fa[1][0][0].coeffs()
        my2 = fmpq_poly([cs[i // 2] if i % 2 == 0 else 0 for i in range(2 * len(cs) - 1)])
        fm = my2.factor()
        ns = len(fm[1]) == 1 and fm[1][0][0].degree() == 10
        log(f"{name} in Q(k) = Q(T^2), minimal polynomial m of degree 5; factors of m(y^2): "
            f"{[(f.degree(), e) for f, e in fm[1]]} -> {name} {'is not' if ns else 'may be'} a square in Q(k)")
        res = res and ns
    if res:
        log("so D is not a square in K (neither D nor D*T^2 is a square in Q(k))")
    return res


if __name__ == "__main__":
    L = json.load(open(sys.argv[1]))
    print(d_nonsquare(parse_poly(L['field']), parse_poly(L['extension_D'])))
